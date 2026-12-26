#!/usr/bin/env python3
"""Tests for summarize_mintx_run_deltas.py."""

from __future__ import annotations

import csv
import io
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

if __package__:
    from . import compare_mintx_runs as compare
    from . import summarize_mintx_run_deltas as deltas
else:
    import compare_mintx_runs as compare
    import summarize_mintx_run_deltas as deltas


SCRIPT = Path(__file__).with_name("summarize_mintx_run_deltas.py")
RUN_ARGS = ("--base-pattern", "base", "--new-pattern", "new", "--variant", ".", "--seed", "1")
SUMMARY_ARGS = ("--base-summary", "base.tsv", "--new-summary", "new.tsv")


class SummarizeMintxRunDeltasTest(unittest.TestCase):
    def invoke_cli(self, root: Path, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            cwd=root,
            capture_output=True,
            text=True,
            timeout=10,
        )

    def invoke_run_cli(self, root: Path, *args: str) -> subprocess.CompletedProcess[str]:
        return self.invoke_cli(root, *RUN_ARGS, *args)

    def test_help_explains_selection_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            result = self.invoke_cli(Path(tmp), "--help")
            self.assertEqual(result.returncode, 0, result.stderr)
            # argparse can wrap a hyphenated option across lines.
            help_text = " ".join(result.stdout.split()).replace("- ", "-")
            self.assertIn("Run pattern mode", help_text)
            self.assertIn("--seed and --seeds", help_text)
            self.assertIn("Summary mode", help_text)
            self.assertIn("Files pair in order by default", help_text)
            self.assertIn("--summary-key and --summary-label cannot be used together", help_text)
            self.assertIn("use the literal header even if its cell is empty", help_text)
            self.assertIn("prefer eval_KEY or report_KEY over KEY", help_text)
            self.assertEqual(help_text.count("requires --summary-filter-groups"), 3)

    def assert_selection_error(self, args: tuple[str, ...], *diagnostics: str) -> None:
        for existing in (True, False):
            with self.subTest(args=args, existing=existing), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                out = root / "results" / "delta.tsv"
                if existing:
                    write_count_inputs(root)
                    out.parent.mkdir()
                    out.write_bytes(b"previous report\n")
                result = self.invoke_cli(root, *args, "--out", str(out))
                if existing:
                    self.assertEqual(out.read_bytes(), b"previous report\n")
                else:
                    self.assertFalse(out.parent.exists())
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                for diagnostic in diagnostics:
                    self.assertIn(diagnostic, result.stderr)

    def test_pattern_mode_rejects_summary_selections(self) -> None:
        for option, value in (
            ("--summary-key", "id"), ("--summary-label", "pair"),
            ("--summary-filter", "id=a"), ("--base-summary-filter", "id=a"),
            ("--new-summary-filter", "id=a"),
        ):
            self.assert_selection_error((*RUN_ARGS, option, value), option, "--base-summary", "--new-summary")

    def test_group_options_require_a_group_file_in_both_modes(self) -> None:
        for mode in (RUN_ARGS, SUMMARY_ARGS):
            for extra in (
                ("--summary-filter-group-next-stage", "next"),
                ("--summary-filter-group-compare-variant=trial",),
                ("--summary-filter-group-next-stage=",),
                ("--summary-filter-group-compare-variant", ""),
                ("--require-summary-filter-group-candidate-delta-gates",),
            ):
                option = extra[0].split("=")[0]
                self.assert_selection_error((*mode, *extra), option, "--summary-filter-groups")

    def test_summary_mode_rejects_seed_options_and_labels_with_keys(self) -> None:
        for extra in (
            ("--seed", "1"), ("--seeds", "1,2"), ("--seed=1",), ("--seeds=1,2",), ("--seed=",), ("--seeds=",),
        ):
            self.assert_selection_error(
                (*SUMMARY_ARGS, *extra), extra[0].split("=")[0], "--base-pattern", "--new-pattern",
            )
        self.assert_selection_error(
            (*SUMMARY_ARGS, "--summary-label=pair", "--summary-key", "id"), "--summary-key", "--summary-label",
        )
        self.assert_selection_error(
            (*SUMMARY_ARGS, "--summary-filter-groups", "missing.tsv", "--seed=1"), "--seed", "--base-pattern",
        )

    def test_existing_mode_errors_take_priority(self) -> None:
        self.assert_selection_error((*RUN_ARGS, *SUMMARY_ARGS), "use either", "--base-summary", "--base-pattern")
        self.assert_selection_error(
            (*RUN_ARGS, "--summary-filter-groups", "groups.tsv", "--summary-filter-group-next-stage", "next"),
            "--summary-filter-groups requires --base-summary/--new-summary",
        )
        self.assert_selection_error(
            (*RUN_ARGS, "--summary-metric", "count", "--summary-key", "id"),
            "--summary-metric and --require-aggregate-summary-sum-delta require summary mode",
        )
        self.assert_selection_error(
            ("--base-summary", "base.tsv", "--seeds=1,2"),
            "--base-summary and --new-summary are both required",
        )
        self.assert_selection_error(
            (*SUMMARY_ARGS, "--summary-key", "id", "--summary-label", "one", "--summary-label", "two"),
            "--summary-label must be repeated once per summary pair",
        )

    def test_group_file_without_candidate_gates_keeps_its_diagnostic(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "groups.tsv").write_text("group\trecommended\nall\ttrue\n")
            result = self.invoke_cli(
                root, *SUMMARY_ARGS, "--summary-filter-groups", "groups.tsv",
                "--require-summary-filter-group-candidate-delta-gates", "--out", "results/delta.tsv",
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.stderr, "summary filter groups contain no candidate_delta_gate values\n")
            self.assertFalse((root / "results").exists())

    def test_empty_metric_names_preserve_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("base.tsv", "new.tsv"):
                write_summary_tsv(root / name, [{"eval_": "1", "report_": "2", "count": "3"}])
            out = root / "delta.tsv"
            for option in (
                "--eval-metric", "--report-metric", "--summary-metric",
                "--require-eval-nonnegative", "--require-eval-nonincreasing",
            ):
                for args in ((option, ""), (option, "count", f"{option}=")):
                    with self.subTest(args=args):
                        out.write_bytes(b"keep")
                        result = self.invoke_cli(root, *SUMMARY_ARGS, "--out", str(out), *args)
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, "")
                        self.assertIn(f"argument {option}: metric name must not be empty", result.stderr)
                        self.assertEqual(out.read_bytes(), b"keep")

    def test_metric_names_preserve_whitespace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("base.tsv", "new.tsv"):
                write_summary_tsv(root / name, [{"eval_ ": "1", "report_ ": "2", " padded ": "3"}])
            result = self.invoke_cli(
                root, *SUMMARY_ARGS, "--eval-metric", " ", "--report-metric= ", "--summary-metric", " padded ",
                "--require-eval-nonnegative= ", "--require-eval-nonincreasing", " ",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = csv.DictReader(io.StringIO(result.stdout), delimiter="\t")
            self.assertEqual(
                [(r["source"], r["metric"], r["new"]) for r in rows if r["row_type"] == "summary_metric"],
                [("eval", " ", "1"), ("report", " ", "2"), ("summary", " padded ", "3")],
            )

    def test_valid_selections_share_metrics_and_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_count_inputs(root)
            (root / "groups.tsv").write_text(
                "group\trecommended\tnext_recommendation_stage\tcompare_variant\tcandidate_delta_gate\n"
                "id=a\ttrue\tnext\ttrial\tcount>=2\n"
            )
            grouped = (
                *SUMMARY_ARGS, "--summary-key", "id", "--summary-filter", "side=unused",
                "--base-summary-filter", "side=base", "--new-summary-filter", "side=new",
                "--summary-filter-groups", "groups.tsv", "--summary-filter-group-next-stage", "next",
                "--summary-filter-group-compare-variant", "trial", "--require-summary-filter-group-candidate-delta-gates",
            )
            for args, labels, expected_gates in (
                ((*RUN_ARGS, "--seeds=2,1", "--seed=3"), ["1", "2", "3"], []),
                ((*SUMMARY_ARGS, "--summary-label", "pair"), ["pair"], []),
                (grouped, ["id=a"], [("2", "ok")]),
            ):
                with self.subTest(args=args):
                    result = self.invoke_cli(
                        root, *args, "--eval-metric", "count", "--report-metric", "count",
                        "--require-eval-nonnegative", "count", "--require-new-report", "count=3",
                        "--require-aggregate-eval-sum-delta", "count>=2", "--tolerance", "0",
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
                    metrics = [r for r in rows if r["row_type"] in ("seed_metric", "summary_metric")]
                    self.assertEqual([r["seed"] for r in metrics if r["source"] == "eval"], labels)
                    gates = [r for r in rows if r["row_type"] == "aggregate_summary_sum_delta_requirement"]
                    self.assertEqual([(r["delta"], r["status"]) for r in gates], expected_gates)

    def assert_output_conflict(self, root: Path, source: Path, out: Path, *args: str) -> None:
        path = root / source
        original = path.read_bytes() if path.exists() else None
        result = self.invoke_cli(root, *args, "--out", str(out))
        if original is None:
            self.assertFalse(path.exists())
        else:
            self.assertEqual(path.read_bytes(), original)
            self.assertTrue((root / out).samefile(path))
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertIn(f"--out {out}", result.stderr)
        self.assertIn(f"input file {source}", result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_empty_patterns_preserve_output(self) -> None:
        for option in ("--base-pattern", "--new-pattern"):
            self.assert_selection_error((*SUMMARY_ARGS, f"{option}="), option, "empty")
            self.assert_selection_error((*RUN_ARGS, option, ""), option, "empty")
            self.assert_selection_error((*RUN_ARGS, option, "{seed:.0}"), "pattern", "{seed:.0}", "empty")

    def test_patterns_preserve_dot_and_whitespace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / " ").mkdir()
            (root / "mintx.eval.tsv").write_text("count\t1\n")
            (root / " " / "mintx.eval.tsv").write_text("count\t3\n")
            result = self.invoke_run_cli(root, "--base-pattern", ".", "--new-pattern", " ", "--eval-metric", "count")
            self.assertEqual(result.returncode, 0, result.stderr)
            metric = next(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            self.assertEqual((metric["base"], metric["new"]), ("1", "3"))

    def test_invalid_patterns_preserve_output(self) -> None:
        for option, pattern in (
            ("--new-pattern", "broken-{seed"),
            ("--base-pattern", "run-{}"),
            ("--base-pattern", "base-{seed:03d}"),
            ("--new-pattern", "new-{seed.missing}"),
            ("--new-pattern", "new-{seed[name]}"),
        ):
            with self.subTest(option=option, pattern=pattern), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                out = root / "delta.tsv"
                out.write_bytes(b"previous summary\n")
                result = self.invoke_run_cli(root, option, pattern, "--out", str(out))
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(out.read_bytes(), b"previous summary\n")
                self.assertNotIn("Traceback", result.stderr)
                self.assertIn("invalid pattern", result.stderr)
                self.assertIn(pattern, result.stderr)
                self.assertIn("{seed}", result.stderr)

    def test_unknown_pattern_key(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            result = self.invoke_run_cli(Path(tmp), "--base-pattern", "base-{other}")
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.stderr, "unknown format key in pattern: 'other'\n")

    def test_patterns_support_string_formatting_and_escaped_braces(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-001", recall="0.8", uncontained="2", preset="none")
            write_run(root / "new-{1}", recall="0.9", uncontained="2", preset="none")
            result = self.invoke_run_cli(
                root, "--base-pattern", "base-{seed:0>3}", "--new-pattern", "new-{{{seed}}}",
                "--eval-metric", "full_transcript_recall",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            metric = next(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            self.assertEqual((metric["base"], metric["new"]), ("0.8", "0.9"))

    def test_out_protects_eval_and_report_on_both_sides(self) -> None:
        for side in ("base", "new"):
            for name in ("mintx.eval.tsv", "mintx.report.tsv"):
                with self.subTest(side=side, name=name), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    write_run(root / side, recall="0.8", uncontained="2", preset="none")
                    source = Path(side) / name
                    out = source if side == "base" else Path("new") / ".." / source
                    self.assert_output_conflict(root, source, out, *RUN_ARGS)

    def test_out_rejects_links_to_custom_inputs_across_seeds(self) -> None:
        args = (
            "--base-pattern", "base-{seed}", "--new-pattern", "new-{seed}",
            "--seeds", "11,13", "--seed", "17", "--variant", "custom",
            "--eval-name", "scores.tsv", "--report-name", "timings.tsv",
        )
        for source, link in (
            (Path("base-13/custom/scores.tsv"), Path.symlink_to),
            (Path("new-17/custom/timings.tsv"), Path.hardlink_to),
        ):
            with self.subTest(source=source), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                path = root / source
                path.parent.mkdir(parents=True)
                path.write_text("count\t3\n")
                alias = root / "alias.tsv"
                link(alias, path)
                self.assert_output_conflict(root, source, alias, *args)

    def test_out_rejects_missing_inputs_before_creating_directories(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = Path("base/mintx.report.tsv")
            evaluation = Path("base/mintx.eval.tsv")
            for source, out in (
                (report, report), (report, report / "copy"),
                (evaluation, evaluation / ".." / "copy"), (evaluation, Path("base")),
            ):
                with self.subTest(out=out):
                    self.assert_output_conflict(root, source, out, *RUN_ARGS)
                    self.assertFalse((root / "base").exists())

    def test_out_rejects_dangling_link_to_missing_summary_input(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            groups = Path("missing/groups.tsv")
            alias = root / "link.tsv"
            alias.symlink_to(groups)
            self.assert_output_conflict(
                root, groups, alias, "--base-summary", "a.tsv", "--new-summary", "b.tsv",
                "--summary-filter-groups", str(groups),
            )
            self.assertTrue(alias.is_symlink())
            self.assertFalse((root / "missing").exists())

    def test_out_protects_repeated_summaries_and_filter_groups(self) -> None:
        for source, link in (
            (Path("base-2.tsv"), None),
            (Path("new-2.tsv"), Path.symlink_to),
            (Path("groups-2.tsv"), Path.hardlink_to),
        ):
            with self.subTest(source=source), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                args = []
                for seed in ("1", "2"):
                    for side in ("base", "new"):
                        name = f"{side}-{seed}.tsv"
                        write_summary_tsv(root / name, [{"seed": seed, "eval_recall": "0.8"}])
                        args.extend([f"--{side}-summary", name])
                    groups = f"groups-{seed}.tsv"
                    write_summary_tsv(root / groups, [{"group": f"seed={seed}", "recommended": "true"}])
                    args.extend(["--summary-filter-groups", groups])

                out = source
                if link:
                    out = root / "alias.tsv"
                    link(out, root / source)
                self.assert_output_conflict(root, source, out, *args)

    def test_out_replaces_adjacent_file_and_matches_stdout(self) -> None:
        for mode in ("runs", "summaries"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                if mode == "runs":
                    for side in ("base", "new"):
                        write_run(root / side, recall="0.8", uncontained="2", preset="none")
                    args = RUN_ARGS
                    out = root / "base" / "delta.tsv"
                else:
                    for side in ("base", "new"):
                        write_summary_tsv(root / f"{side}.tsv", [{"eval_full_transcript_recall": "0.8"}])
                    args = ("--base-summary", "base.tsv", "--new-summary", "new.tsv")
                    out = root / "delta.tsv"
                inputs = {path: path.read_bytes() for path in root.rglob("*.tsv")}
                out.write_text("previous output\n")
                expected = self.invoke_cli(root, *args)
                self.assertEqual(expected.returncode, 0, expected.stderr)
                result = self.invoke_cli(root, *args, "-o", str(out))
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, f"{out}\n")
                self.assertEqual(out.read_text(), expected.stdout)
                for path, original in inputs.items():
                    self.assertEqual(path.read_bytes(), original)

    def test_first_report_metric_controls_exact_requirement(self) -> None:
        for report, actual, status, gate, exit_code in (
            ("engine\tlong-consensus\ncount\t2\n", "long-consensus", "different", "ok", 0),
            ("engine\tv3", "v3", "same", "failed", 1),
            ("value\tkey\n\tengine\n", "", "missing", "failed", 1),
            ("", "", "missing", "failed", 1),
            (None, "", "missing", "failed", 1),
        ):
            with self.subTest(report=report), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                (root / "base").mkdir()
                (root / "new").mkdir()
                (root / "base" / "mintx.report.tsv").write_text("engine\tv3")
                if report is not None:
                    (root / "new" / "mintx.report.tsv").write_text(report)
                result = self.invoke_run_cli(
                    root, "--report-metric", "engine", "--require-new-report", "engine=long-consensus",
                )
                self.assertEqual(result.returncode, exit_code, result.stderr)
                rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                metric, requirement = [row for row in rows if row["metric"] == "engine"]
                self.assertEqual((metric["base"], metric["new"], metric["status"]), ("v3", actual, status))
                self.assertEqual(requirement["row_type"], "new_report_requirement")
                self.assertEqual((requirement["new"], requirement["status"]), (actual, gate))

    def assert_empty_report_requirement(
        self, root: Path, new_path: str, actual: str, status: str, *args: str,
    ) -> None:
        result = self.invoke_cli(
            root, *args, "--require-new-report", "engine=", "--out", "deltas.tsv",
        )
        self.assertEqual(result.returncode, 0 if status == "ok" else 1, result.stderr)
        self.assertEqual(result.stderr, "")
        self.assertEqual(result.stdout, "deltas.tsv\n")
        rows = read_tsv(root / "deltas.tsv")
        (gate,) = [row for row in rows if row["row_type"] == "new_report_requirement"]
        self.assertEqual((gate["metric"], gate["new"], gate["status"]), ("engine", actual, status))
        self.assertEqual((gate["new_path"], gate["note"]), (new_path, "expected="))

    def test_empty_report_requirement_in_runs(self) -> None:
        for report, actual, status in (
            (None, "", "failed"),
            ("", "", "failed"),
            ("Engine\t\n", "", "failed"),
            ("engine\t \n", " ", "failed"),
            ("engine\t\n", "", "ok"),
        ):
            with self.subTest(report=report), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                (root / "new").mkdir()
                if report is not None:
                    (root / "new" / "mintx.report.tsv").write_text(report)
                self.assert_empty_report_requirement(root, "new/mintx.report.tsv", actual, status, *RUN_ARGS)

    def test_empty_report_requirement_in_summaries(self) -> None:
        for candidate, actual, status in (
            ({"other": ""}, "", "failed"),
            ({"report_Engine": ""}, "", "failed"),
            ({"engine": ""}, "", "ok"),
            ({"engine": "v1", "report_engine": ""}, "", "ok"),
            ({"report_engine": "v1", "engine": ""}, "v1", "failed"),
        ):
            with self.subTest(candidate=candidate), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_summary_tsv(root / "base.tsv", [{"report_engine": ""}])
                write_summary_tsv(root / "new.tsv", [candidate])
                self.assert_empty_report_requirement(
                    root, "new.tsv", actual, status, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                )

    def test_summary_metric_values_respect_source_and_header_order(self) -> None:
        for source, other in (("eval", "report"), ("report", "eval")):
            key = f"{source}_score"
            other_key = f"{other}_score"
            for literal in ("4", ""):
                row = {
                    "score": "1", key: literal, f"{source}_{key}": "0",
                    other_key: "2", f"{source}_{other_key}": "3",
                    f"{source}_{source}_only": "5", "plain": "6",
                }
                for reverse in (False, True):
                    with self.subTest(source=source, literal=literal, reverse=reverse):
                        headers = dict(reversed(row.items())) if reverse else row
                        values = deltas.summary_metric_values(headers, source)
                        self.assertEqual(values[key], literal)
                        self.assertEqual(values["score"], literal)
                        self.assertEqual(values[f"{source}_{key}"], "0")
                        self.assertEqual(values[other_key], "3")
                        self.assertEqual(values[f"{source}_only"], "5")
                        self.assertNotIn("only", values)
                        self.assertEqual(values["plain"], "6")

    def test_summary_numeric_and_exact_gates_use_literal_qualified_headers(self) -> None:
        for literal, doubled, expected, numeric_status, exact_status in (
            ("4", "0", "4", "ok", "ok"),
            ("0", "4", "4", "failed", "failed"),
            ("", "4", "", "missing", "ok"),
        ):
            with self.subTest(literal=literal), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                candidate = {
                    "score": "1", "eval_score": literal, "eval_eval_score": doubled,
                    "report_report_score": doubled, "report_score": literal,
                }
                write_summary_tsv(root / "base.tsv", [dict.fromkeys(candidate, "0")])
                write_summary_tsv(root / "new.tsv", [candidate])
                result = self.invoke_cli(
                    root, *SUMMARY_ARGS, "--eval-metric", "score", "--report-metric", "score",
                    "--require-aggregate-eval-sum-delta", "eval_score>=2",
                    "--require-new-report-sum", "report_score>=2",
                    "--require-new-report", f"report_score={expected}",
                    "--require-aggregate-summary-sum-delta", "score<=1",
                )
                self.assertEqual(result.stderr, "")
                self.assertEqual(result.returncode, 0 if numeric_status == "ok" else 1)
                rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
                gates = {r["row_type"]: r for r in rows if r["row_type"].endswith("_requirement")}
                self.assertEqual(gates["aggregate_eval_sum_delta_requirement"]["status"], numeric_status)
                self.assertEqual(gates["new_report_sum_requirement"]["status"], numeric_status)
                exact = gates["new_report_requirement"]
                self.assertEqual((exact["new"], exact["status"]), (literal, exact_status))
                raw = gates["aggregate_summary_sum_delta_requirement"]
                self.assertEqual((raw["new"], raw["status"]), ("1", "ok"))

    def test_headerless_numeric_metrics_and_legacy_headers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side, evaluation, report in (
                ("base", "unit\tvalue\tmetric\nratio\t0.5\trecall\n", "label\tamount\tunit\ncount\t1\titems\n"),
                ("new", "\nrecall\t0.75", "count\t3"),
            ):
                run = root / side
                run.mkdir()
                (run / "mintx.eval.tsv").write_text(evaluation)
                (run / "mintx.report.tsv").write_text(report)

            result = self.invoke_run_cli(
                root, "--eval-metric", "recall", "--report-metric", "count",
                "--require-eval-nonnegative", "recall", "--require-new-report-sum", "count>=3",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
            by_key = {(row["row_type"], row["metric"]): row for row in rows}
            self.assertEqual(by_key[("seed_metric", "recall")]["delta"], "0.25")
            self.assertEqual(by_key[("aggregate_sum", "count")]["delta"], "2")
            self.assertEqual(by_key[("new_report_sum_requirement", "count")]["status"], "ok")

    def test_report_sum_respects_named_pairs_and_legacy_layouts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "base").mkdir()
            (root / "new").mkdir()
            (root / "base" / "mintx.report.tsv").write_text("count\t7\n")
            for report, value, status, code in (
                ("key\tvalue\ncount\n", "", "missing", 1),
                ("metric\tother\tvalue\ncount\t7\t\n", "", "missing", 1),
                ("other\tvalue\tmetric\ncount\t7\t\n", "", "missing", 1),
                ("metric\tother\tvalue\ncount\t1\t7\n", "7", "ok", 0),
                ("other\tvalue\tkey\nitems\t7\tcount\n", "7", "ok", 0),
                ("metric\tnote\tvalue\tnote\ncount\ta\t7\tb\n", "7", "ok", 0),
                ("label\tamount\tmetric\tvalue\ncount\t7\t\t\n", "7", "ok", 0),
                ("\ufeffcount\t7\n", "7", "ok", 0),
                ("\ufeffvalue\tkey\n7\tcount\n", "7", "ok", 0),
            ):
                with self.subTest(report=report):
                    (root / "new" / "mintx.report.tsv").write_text(report, encoding="utf-8")
                    result = self.invoke_run_cli(root, "--require-new-report-sum", "count>=7")
                    self.assertEqual(result.returncode, code, result.stderr)
                    rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                    by_type = {row["row_type"]: row for row in rows if row["metric"] == "count"}
                    metric = by_type["seed_metric"]
                    self.assertEqual((metric["new"], metric["status"]), (value, status))
                    self.assertEqual(by_type["new_report_sum_requirement"]["status"], status)

    def test_invalid_wide_tables_cannot_pass_summary_gate(self) -> None:
        for name, data, diagnostic in (
            ("new.tsv", b"", "missing TSV header"),
            ("new.tsv", b"id\tcount\tcount\na\t0\t12\n", "duplicate header 'count'"),
            ("base.tsv", b"id\tcount\t  \na\t0\t\n", "blank header"),
            ("new.tsv", b"id\tcount\na\t12\textra\n", "expected 2 columns, got 3"),
            ("new.tsv", b"id\tcount\na\t12\n\nb\n", "line 4: expected 2 columns, got 1"),
            ("new.tsv", b'id\tcount\na\t"12\n', "invalid TSV"),
            ("base.tsv", b"id\tcount\na\t\xff\n", "invalid UTF-8"),
            ("groups.tsv", b"group\trecommended\trecommended\nall\tfalse\ttrue\n", "duplicate header"),
            ("groups.tsv", b"group\trecommended\nall\ttrue\textra\n", "expected 2 columns, got 3"),
            ("groups.tsv", b"group\trecommended\tcompare_variant\nall\ttrue\n", "expected 3 columns, got 2"),
            ("groups.tsv", b'group\trecommended\nall\t"true"x\n', "invalid TSV"),
        ):
            with self.subTest(name=name, data=data), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                (root / "base.tsv").write_bytes(b"id\tcount\na\t0\n")
                (root / "new.tsv").write_bytes(b"id\tcount\na\t12\n")
                (root / "groups.tsv").write_bytes(b"group\trecommended\nall\ttrue\n")
                (root / name).write_bytes(data)
                out = root / "delta.tsv"
                out.write_bytes(b"keep me")
                result = self.invoke_cli(
                    root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                    "--summary-key", "id", "--summary-filter", "id=a",
                    "--summary-filter-groups", "groups.tsv",
                    "--require-aggregate-summary-sum-delta", "count>=10", "--out", str(out),
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertIn(name, result.stderr)
                self.assertIn(diagnostic, result.stderr)
                self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                self.assertEqual(out.read_bytes(), b"keep me")

    def summary_filter_error(self, root: Path, option: str, value: str) -> str:
        (root / "base.tsv").write_bytes(b"id\tcount\na\t0\n")
        (root / "new.tsv").write_bytes(b"id\tcount\na\t12\n")
        out = root / "delta.tsv"
        out.write_bytes(b"previous summary\n")
        result = self.invoke_cli(
            root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
            "--summary-key", "id", option, value,
            "--require-aggregate-summary-sum-delta", "count>=10", "--out", str(out),
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertEqual(out.read_bytes(), b"previous summary\n")
        self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
        self.assertNotIn("--require-new-report", result.stderr)
        return result.stderr

    def test_missing_summary_filter_fields_cannot_pass_aggregate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "groups.tsv").write_bytes(b"group\trecommended\ntypo=\ttrue\n")
            for option, value, diagnostic in (
                ("--summary-filter", "typo=", "no paired rows"),
                ("--base-summary-filter", "typo=", "summary key mismatch"),
                ("--new-summary-filter", "typo=", "summary key mismatch"),
                ("--summary-filter-groups", "groups.tsv", "no paired rows"),
            ):
                with self.subTest(option=option):
                    self.assertIn(diagnostic, self.summary_filter_error(root, option, value))

    def test_malformed_summary_filters_name_their_option(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            for option in ("--summary-filter", "--base-summary-filter", "--new-summary-filter"):
                for value in ("bad", "=bad"):
                    with self.subTest(option=option, value=value):
                        error = self.summary_filter_error(Path(tmp), option, value)
                        self.assertIn(option, error)
                        self.assertIn(value, error)

    def test_invalid_summary_filter_groups_identify_file_and_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for sep in (",", "|"):
                for text, diagnostic in (
                    (sep * 2, "empty clause"),
                    (f"{sep}id=a", "empty clause"),
                    (f"id=a{sep}{sep}id=a", "empty clause"),
                    (f"id=a{sep}", "empty clause"),
                    (f"id={sep}id=a", "conflicting"),
                ):
                    with self.subTest(group=text):
                        write_summary_tsv(root / "groups.tsv", [{"group": text, "recommended": "true"}])
                        error = self.summary_filter_error(root, "--summary-filter-groups", "groups.tsv")
                        self.assertIn("groups.tsv", error)
                        self.assertIn(repr(text), error)
                        self.assertIn(diagnostic, error)

    def test_compare_group_literal_comma_cannot_select_a_passing_pair(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "source.tsv").write_bytes(
                b"compare_variant\tid\ta\treport_count\nbase\t1\tX,b=Y\t1\nnew\t1\tX,b=Y\t9\n"
            )
            producer = subprocess.run(
                [sys.executable, SCRIPT.with_name("summarize_compare_variant_delta_groups.py"),
                 "--summary", "source.tsv", "--baseline-variant", "base", "--candidate-variant", "new",
                 "--pair-key", "id", "--group-by", "a", "--require-report-sum", "count>=5",
                 "--require-passing-group", "--out", "groups.tsv"],
                cwd=root, capture_output=True, text=True, timeout=10,
            )
            self.assertEqual(producer.returncode, 0, producer.stderr)
            (group,) = read_tsv(root / "groups.tsv")
            self.assertEqual(group["group"], "a=X,b=Y")
            self.assertEqual(group["summary_filters"], "--variant-delta-summary-filter a=X,b=Y")
            (root / "panel.tsv").write_bytes(
                b"id\ta\tb\treport_count\n1\tX,b=Y\tY\t1\n2\tX\tY\t9\n"
            )
            result = self.invoke_cli(
                root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertEqual(result.stderr, "")
            rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
            (pair,) = [r for r in rows if r["row_type"] == "summary_metric" and r["metric"] == "count"]
            self.assertEqual((pair["seed"], pair["new"]), ("id=1", "1"))
            (gate,) = [r for r in rows if r["row_type"] == "summary_filter_group_report_sum_requirement"]
            self.assertEqual((gate["seed"], gate["new"], gate["status"]), ("a=X,b=Y", "1", "failed"))
            self.assertEqual(gate["note"], "min_new_sum=5;base_seen=1;new_seen=1;expected=1")

    def test_compare_group_replays_qualified_metrics_on_the_same_panel(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_summary_tsv(root / "panel.tsv", [
                {"compare_variant": "base", "id": "1", "score": "0", "eval_score": "0",
                 "eval_eval_score": "0", "report_score": "0", "report_report_score": "0"},
                {"compare_variant": "new", "id": "1", "score": "1", "eval_score": "4",
                 "eval_eval_score": "0", "report_score": "5", "report_report_score": "0"},
            ])
            producer = subprocess.run(
                [sys.executable, SCRIPT.with_name("summarize_compare_variant_delta_groups.py"),
                 "--summary", "panel.tsv", "--baseline-variant", "base", "--candidate-variant", "new",
                 "--pair-key", "id", "--group-by", "id", "--require-eval-sum-delta", "eval_score>=2",
                 "--require-report-sum", "report_score>=2", "--require-passing-group", "--out", "groups.tsv"],
                cwd=root, capture_output=True, text=True, timeout=10,
            )
            self.assertEqual(producer.returncode, 0, producer.stderr)
            result = self.invoke_cli(
                root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                "--base-summary-filter", "compare_variant=base", "--new-summary-filter", "compare_variant=new",
                "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = csv.DictReader(io.StringIO(result.stdout), delimiter="\t")
            self.assertCountEqual(
                [(r["metric"], r["new"], r["status"]) for r in rows if r["row_type"].endswith("_requirement")],
                [("eval_score", "4", "ok"), ("report_score", "5", "ok")],
            )

    def test_compare_group_thresholds_survive_replay(self) -> None:
        def panel_row(variant: str, value: str) -> dict[str, str]:
            return {
                "compare_variant": variant, "id": "1", "report_value": value,
                "eval_score": f"-{value}", "gain": value,
            }

        # Each bound and replay value share a display string. Rounding the bound
        # to that string used to give a false pass, then a false failure.
        for bound, observed, displayed, status in (
            ("12345.00000004", "12345", "12345", "failed"),
            ("12345.00000006", "12345.00000008", "12345.0000001", "ok"),
            ("5", "5", "5", "ok"),
            ("0.1", "0.1", "0.1", "ok"),
        ):
            with self.subTest(bound=bound), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                base = panel_row("base", "0")
                write_summary_tsv(root / "panel.tsv", [base, panel_row("new", bound)])
                producer = subprocess.run(
                    [sys.executable, SCRIPT.with_name("summarize_compare_variant_delta_groups.py"),
                     "--summary", "panel.tsv", "--baseline-variant", "base", "--candidate-variant", "new",
                     "--pair-key", "id", "--group-by", "id", "--require-report-sum", f"value>={bound}",
                     "--require-eval-sum-delta", f"score<=-{bound}",
                     "--require-summary-sum-delta", f"gain>={bound}",
                     "--require-passing-group", "--out", "groups.tsv"],
                    cwd=root, capture_output=True, text=True, timeout=10,
                )
                self.assertEqual(producer.returncode, 0, producer.stderr)
                write_summary_tsv(root / "base.tsv", [base])
                write_summary_tsv(root / "new.tsv", [panel_row("new", observed)])
                result = self.invoke_cli(
                    root, "--base-summary", "base.tsv", "--new-summary", "new.tsv", "--summary-key", "id",
                    "--summary-filter-groups", "groups.tsv",
                    "--require-summary-filter-group-candidate-delta-gates",
                )
                self.assertEqual(result.stderr, "")
                self.assertEqual(result.returncode, 1 if status == "failed" else 0)
                groups = {r["source"]: r for r in read_tsv(root / "groups.tsv")}
                self.assertEqual(groups["report"]["candidate_sum"], displayed)
                self.assertEqual(groups["report"]["requirement"], f"sum>={bound}")
                self.assertEqual(groups["eval"]["requirement"], f"delta<=-{bound}")
                self.assertEqual(groups["summary"]["requirement"], f"delta>={bound}")
                rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
                (audit,) = [r for r in rows if r["row_type"] == "summary_filter_group"]
                for source, field, expected in (
                    ("report", "required_report_sum", f"value>={bound}"),
                    ("eval", "required_eval_sum_delta", f"score<=-{bound}"),
                    ("summary", "required_summary_sum_delta", f"gain>={bound}"),
                    ("summary", "candidate_delta_gate", f"gain>={bound}"),
                ):
                    self.assertEqual(groups[source][field], expected)
                    self.assertEqual(audit[f"summary_filter_group_{field}"], expected)
                gates = [r for r in rows if r["row_type"].endswith("_requirement")]
                counts = ";base_seen=1;new_seen=1;expected=1"
                summary_note = f"require_delta>={bound}{counts}"
                self.assertCountEqual(
                    [(r["status"], r["new"], r["note"]) for r in gates],
                    [
                        (status, displayed, f"min_new_sum={bound}{counts}"),
                        (status, f"-{displayed}", f"require_delta<=-{bound}{counts}"),
                        (status, displayed, f"summary_filter_group_required_summary_sum_delta;{summary_note}"),
                        (status, displayed, f"summary_filter_group_candidate_delta_gate;{summary_note}"),
                    ],
                )

    def test_direct_aggregate_notes_preserve_float_thresholds(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "base.tsv").write_bytes(b"value\n0\n")
            (root / "new.tsv").write_bytes(b"value\n1\n")
            bound = "1.0000000000000002"
            result = self.invoke_cli(
                root, "--base-summary", "base.tsv", "--new-summary", "new.tsv", "--tolerance", "0",
                "--require-new-report-sum", f"value>={bound}",
                "--require-aggregate-eval-sum-delta", f"value>={bound}",
                "--require-aggregate-summary-sum-delta", f"value>={bound}",
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertEqual(result.stderr, "")
            rows = csv.DictReader(io.StringIO(result.stdout), delimiter="\t")
            gates = [r for r in rows if r["row_type"].endswith("_requirement")]
            self.assertCountEqual(
                [(r["source"], r["status"], r["note"].split(";")[0]) for r in gates],
                [("report", "failed", f"min_new_sum={bound}"),
                 ("eval", "failed", f"require_delta>={bound}"),
                 ("summary", "failed", f"require_delta>={bound}")],
            )

    def test_report_groups_round_trip_quoted_values_and_literal_separators(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            labels = ["X|Y", "  O'Brien, \"West\"  "]
            write_summary_tsv(root / "panel.tsv", [
                {"id": str(i), "tag": tag, "report_count": str(i)}
                for i, tag in enumerate(["skip", *labels])
            ])
            producer = subprocess.run(
                [sys.executable, SCRIPT.with_name("summarize_mintx_report_sum_groups.py"),
                 "--summary", "panel.tsv", "--group-by", "tag", "--require-sum", "count>=1",
                 "--out", "groups.tsv"],
                cwd=root, capture_output=True, text=True, timeout=10,
            )
            self.assertEqual(producer.returncode, 0, producer.stderr)
            result = self.invoke_cli(
                root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                "--summary-key", "id", "--summary-filter-groups", "groups.tsv", "--report-metric", "count",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
            audits = [r["seed"] for r in rows if r["row_type"] == "summary_filter_group"]
            self.assertEqual(audits, sorted(f"tag={tag}" for tag in labels))
            pairs = [r["seed"] for r in rows if r["row_type"] == "summary_metric" and r["metric"] == "count"]
            self.assertEqual(pairs, ["id=1", "id=2"])

    def test_summary_filter_group_audit_hints_replay_as_literal_arguments(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tag = "O'Brien; \"West\"\\path"
            write_summary_tsv(root / "panel.tsv", [
                {"id": "1", "kind": "A", "tag": tag, "-x": "no"},
                {"id": "2", "kind": "B", "tag": tag, "-x": "yes"},
                {"id": "3", "kind": "A", "tag": "other", "-x": "no"},
            ])
            write_summary_tsv(root / "groups.tsv", [
                {"group": f"tag={tag},kind=A", "recommended": "true"},
                {"group": "-x=yes", "recommended": "true"},
                {"group": "all", "recommended": "true"},
            ])

            def select(*filters: str) -> list[dict[str, str]]:
                result = self.invoke_cli(
                    root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                    "--summary-key", "id", "--summary-metric", "id", *filters,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                return list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))

            rows = select("--summary-filter-groups", "groups.tsv")
            hints = {}
            for row in rows:
                if row["row_type"] == "summary_filter_group":
                    hint, *metadata = row["note"].rsplit(";", 4)
                    self.assertEqual(metadata, [
                        "candidate_delta_gates=0", "required_eval_sum_deltas=0",
                        "required_report_sums=0", "required_summary_sum_deltas=0",
                    ])
                    hints[row["seed"]] = hint
            self.assertEqual(hints["all"], "matches_all_summary_rows")
            for group, expected, seed in (
                (
                    f"kind=A,tag={tag}",
                    ["--summary-filter", "kind=A", "--summary-filter", f"tag={tag}"],
                    "id=1",
                ),
                ("-x=yes", ["--summary-filter=-x=yes"], "id=2"),
            ):
                with self.subTest(group=group):
                    argv = shlex.split(hints[group])
                    self.assertEqual(argv, expected)
                    pairs = [
                        r["seed"] for r in select(*argv)
                        if r["row_type"] == "summary_metric" and r["metric"] == "id"
                    ]
                    self.assertEqual(pairs, [seed])

    def test_group_hints_must_match_the_options_and_label_in_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "panel.tsv").write_bytes(b"id\ta\tb\tc\n1\tX\tY\tZ\n2\tX,b=Y\tY\tZ\n")
            option = "--variant-delta-summary-filter"
            label = "a=X,b=Y,c=Z"
            unsorted_hint = f"{option} c=Z {option} a=X,b=Y"
            for group, hint, expected in (
                ("c=Z,a=X,b=Y", unsorted_hint, ["id=2"]),
                (label, unsorted_hint, ["id=1"]),
                (label, "", ["id=1"]),
                (label, f"{option} a=X,b=Y", ["id=1"]),
                (label, f"{option} a=X,b=Y --summary-filter c=Z", ["id=1"]),
                (label, f"{option} {label} {option}", ["id=1"]),
                (label, f"{option} '{label}", ["id=1"]),
                (label, f"{option} {label} ; touch marker", ["id=1"]),
                ("a=X|b=Y|c=Z", f"{option} {label}", ["id=1"]),
                ("all", f"{option} a=X", ["id=1", "id=2"]),
            ):
                with self.subTest(group=group, hint=hint):
                    write_summary_tsv(root / "groups.tsv", [
                        {"group": group, "summary_filters": hint, "recommended": "true"},
                    ])
                    result = self.invoke_cli(
                        root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                        "--summary-key", "id", "--summary-filter-groups", "groups.tsv", "--summary-metric", "id",
                    )
                    self.assertFalse((root / "marker").exists())
                    self.assertEqual(result.returncode, 0, result.stderr)
                    rows = csv.DictReader(io.StringIO(result.stdout), delimiter="\t")
                    pairs = [r["seed"] for r in rows if r["row_type"] == "summary_metric" and r["metric"] == "id"]
                    self.assertEqual(pairs, expected)

    def test_group_hints_preserve_clause_and_duplicate_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            option = "--variant-delta-summary-filter"
            for item, diagnostic in (
                ("id=b", "conflicting values for 'id'"), ("=b", "empty key"), ("bad", "not KEY=VALUE"),
            ):
                with self.subTest(item=item):
                    group = f"id=a,{item}"
                    write_summary_tsv(root / "groups.tsv", [{
                        "group": group, "recommended": "true", "summary_filters": f"{option} id=a {option} {item}",
                    }])
                    error = self.summary_filter_error(root, "--summary-filter-groups", "groups.tsv")
                    self.assertIn(diagnostic, error)
                    self.assertIn(repr(group), error)

    def test_empty_summary_values_and_equivalent_group_encodings(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "panel.tsv").write_bytes(b"id\ttag\tcount\na\t\t1\na\tother\t2\nb\t\t3\n")

            def select(*filters: str) -> bytes:
                result = self.invoke_cli(
                    root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                    "--summary-metric", "count", "--out", "delta.tsv", *filters,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                rows = read_tsv(root / "delta.tsv")
                (pair,) = [r for r in rows if r["row_type"] == "summary_metric" and r["source"] == "summary"]
                self.assertEqual((pair["base"], pair["new"]), ("1", "1"))
                return (root / "delta.tsv").read_bytes()

            select("--summary-filter", "id=a", "--summary-filter", "tag=")
            select(
                "--summary-filter", "id=a", "--summary-filter", "tag=other",
                "--base-summary-filter", "tag=unused", "--base-summary-filter", "tag=",
                "--new-summary-filter", "tag=",
            )
            outputs = []
            for text in ("id=a,tag=", "id=a|tag=", "id=a,tag=,tag="):
                with self.subTest(group=text):
                    write_summary_tsv(root / "groups.tsv", [{"group": text, "recommended": "true"}])
                    outputs.append(select("--summary-filter-groups", "groups.tsv"))
            self.assertEqual(len(set(outputs)), 1)

    def test_group_matching_across_summaries_with_different_fields(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "one.tsv").write_bytes(b"id\ttag\treport_count\na\t\t1\n")
            (root / "two.tsv").write_bytes(b"id\tkind\treport_count\nb\tx=y\t2\nc\tother\t50\n")
            (root / "groups.tsv").write_bytes(
                b"group\trecommended\trequired_report_sum\ntag=\ttrue\tcount>=1\nkind=x=y\ttrue\tcount>=2\n"
            )
            result = self.invoke_cli(
                root, "--base-summary", "one.tsv", "--new-summary", "one.tsv",
                "--base-summary", "two.tsv", "--new-summary", "two.tsv",
                "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            pairs = [r for r in rows if r["row_type"] == "summary_metric" and r["metric"] == "count"]
            self.assertEqual([r["seed"] for r in pairs], ["id=a", "id=b"])
            gates = [r for r in rows if r["row_type"] == "summary_filter_group_report_sum_requirement"]
            self.assertCountEqual([(r["seed"], r["new"]) for r in gates], [("tag=", "1"), ("kind=x=y", "2")])

    def test_indexed_group_matches_agree_with_scan_in_replay_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "groups.tsv"
            labels = ["tag=blue", "kind=x,tag=", "all", "tag=", "kind=x,tag=blue"]
            write_summary_tsv(path, [
                {"group": label, "recommended": "true", "next_replay_order": str(i)}
                for i, label in enumerate(labels)
            ])
            groups = deltas.read_summary_filter_groups([path])
            # Direct callers can supply different column orders and duplicate groups.
            groups[1].filters = {"tag": "", "kind": "x"}
            groups.append(groups[3])
            indexed = deltas._prepare_group_filters(groups)
            rows = [
                {}, {"kind": "x"}, {"tag": ""}, {"kind": "x", "tag": ""},
                {"kind": "x", "tag": "blue"}, {"kind": "y", "tag": "blue"},
            ]
            for base in rows:
                for new in rows:
                    with self.subTest(base=base, new=new):
                        pair = {"base_row": base, "new_row": new}
                        self.assertEqual(
                            deltas.matching_summary_filter_groups(pair, indexed),
                            deltas.matching_summary_filter_groups(pair, groups),
                        )

    def test_indexed_group_filter_distinguishes_missing_and_empty_before_pairing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "base.tsv").write_bytes(b"id\na\n")
            (root / "new.tsv").write_bytes(b"id\ttag\na\t\n")
            (root / "groups.tsv").write_bytes(b"group\trecommended\ntag=\ttrue\ntag=x\ttrue\n")
            result = self.invoke_cli(
                root, *SUMMARY_ARGS, "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.stderr, "summary key mismatch: baseline_only=none; candidate_only=(a)\n")

    def test_independent_group_filtering_and_shared_group_coverage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "groups.tsv").write_bytes(
                b"group\trecommended\trequired_report_sum\n"
                b"batch=a\ttrue\tcount>=1\nbatch=b\ttrue\tcount>=1\n"
            )
            args = ["--summary-filter-groups", "groups.tsv", "--eval-metric", "score", "--report-metric", "count"]
            labels = []
            for i, (batch, count) in enumerate([("b", "10"), ("a", "20"), ("a", "")], 1):
                for side, group, value in (("base", "a", str(i)), ("new", batch, count)):
                    path = f"{side}{i}.tsv"
                    (root / path).write_text(
                        f"id\tbatch\treport_count\n{i}\t{group}\t{value}\n\toutside\t99\n"
                    )
                    args.extend([f"--{side}-summary", path])
                labels.extend(["--summary-label", f"id={i}"])

            outputs = []
            for output, pairing in (("keyed.tsv", ["--summary-key", "id"]), ("ordered.tsv", labels)):
                result = self.invoke_cli(root, *args, *pairing, "--out", output)
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertEqual(result.stderr, "")
                outputs.append((root / output).read_bytes())
            self.assertEqual(outputs[0], outputs[1])
            rows = read_tsv(root / "keyed.tsv")
            # The first pair changes batches. It counts globally but in neither group.
            (total,) = [r for r in rows if r["row_type"] == "aggregate_sum" and r["metric"] == "count"]
            self.assertEqual((total["base"], total["new"]), ("6", "30"))
            gates = [r for r in rows if r["row_type"] == "summary_filter_group_report_sum_requirement"]
            self.assertEqual(
                [(r["seed"], r["status"], r["base"], r["new"]) for r in gates],
                [("batch=a", "partial", "5", "20"), ("batch=b", "missing", "0", "0")],
            )
            self.assertIn("base_seen=2;new_seen=1;expected=2", gates[0]["note"])
            self.assertEqual(gates[0]["ratio"], "4")
            self.assertIn("base_seen=0;new_seen=0;expected=0", gates[1]["note"])

    def test_invalid_summary_paths_do_not_create_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "base.tsv").write_bytes(b"id\tcount\na\t0\n")
            (root / "directory").mkdir()
            (root / "loop").symlink_to("loop")
            for name in ("missing.tsv", "directory", "loop"):
                with self.subTest(name=name):
                    result = self.invoke_cli(
                        root, "--base-summary", "base.tsv", "--new-summary", name,
                        "--out", "results/delta.tsv",
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertIn(name, result.stderr)
                    self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                    self.assertFalse((root / "results").exists())

    def test_duplicate_summary_pair_cannot_inflate_aggregate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "base.tsv").write_text("id\tcount\nA\t0\n")
            (root / "new.tsv").write_text("id\tcount\nA\t6\n")
            pair = ("--base-summary", "base.tsv", "--new-summary", "new.tsv")
            gate = ("--require-aggregate-summary-sum-delta", "count>=10")
            result = self.invoke_cli(root, *pair, *gate)
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertEqual(result.stderr, "")
            rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
            [requirement] = [r for r in rows if r["row_type"] == "aggregate_summary_sum_delta_requirement"]
            self.assertEqual((requirement["delta"], requirement["status"]), ("6", "failed"))

            result = self.invoke_cli(root, *pair, *pair, *gate)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertIn("duplicate summary pair", result.stderr)
            self.assertIn("base.tsv", result.stderr)
            self.assertIn("new.tsv", result.stderr)

    def test_duplicate_summary_pair_ignores_labels_and_links_before_output(self) -> None:
        for link, out in ((Path.symlink_to, "delta.tsv"), (Path.hardlink_to, "nested/delta.tsv")):
            with self.subTest(link=link), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for side, count in (("base", 0), ("new", 6)):
                    path = root / f"{side}.tsv"
                    path.write_text(f"id\tcount\nA\t{count}\n")
                    link(root / f"{side}-alias.tsv", path)
                (root / "delta.tsv").write_text("keep me")
                result = self.invoke_cli(
                    root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                    "--base-summary", "new.tsv", "--new-summary", "base.tsv",
                    "--base-summary", "base-alias.tsv", "--new-summary", "new-alias.tsv",
                    "--summary-label", "first", "--summary-label", "reverse", "--summary-label", "last",
                    "--out", out,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertIn("duplicate summary pair", result.stderr)
                self.assertIn("base-alias.tsv", result.stderr)
                self.assertIn("new-alias.tsv", result.stderr)
                self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                self.assertEqual((root / "delta.tsv").read_text(), "keep me")
                self.assertFalse((root / "nested").exists())

    def test_distinct_ordered_summary_pairs_can_share_files_and_contents(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, count in (("base", 0), ("new", 6), ("base-copy", 0), ("new-copy", 6)):
                (root / name).write_text(f"id\tcount\nA\t{count}\n")
            pairs = [
                ("base", "new", "6"), ("base", "new-copy", "6"), ("base-copy", "new", "6"),
                ("base", "base", "0"), ("new", "base", "-6"),
            ]
            args = []
            for base, new, _ in pairs:
                args.extend(("--base-summary", base, "--new-summary", new))
            result = self.invoke_cli(root, *args, "--require-aggregate-summary-sum-delta", "count>=10")
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            metrics = [r for r in rows if r["row_type"] == "summary_metric" and r["source"] == "summary"]
            self.assertEqual([(r["base_path"], r["new_path"], r["delta"]) for r in metrics], pairs)
            [gate] = [r for r in rows if r["row_type"] == "aggregate_summary_sum_delta_requirement"]
            self.assertEqual((gate["delta"], gate["status"]), ("12", "ok"))

    def test_repeated_keyed_summaries_still_report_duplicate_keys(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, key in (("base", "A"), ("other", "B"), ("new", "A")):
                (root / name).write_text(f"id\tcount\n{key}\t6\n")
            for second_base, side in (("base", "baseline"), ("other", "candidate")):
                with self.subTest(side=side):
                    result = self.invoke_cli(
                        root, "--base-summary", "base", "--new-summary", "new",
                        "--base-summary", second_base, "--new-summary", "new", "--summary-key", "id",
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertIn(f"duplicate {side} summary key", result.stderr)
                    self.assertIn("id=A", result.stderr)

    def test_wide_table_can_supply_both_sides_with_distinct_filters(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "panel.tsv").write_bytes(
                b'\xef\xbb\xbf"id"\t_source_path\tcount\tnote\r\n\r\n'
                b'"a\tb\nc"\tbase\t0\t\r\n\r\n"a\tb\nc"\tnew\t12\t\r\n'
            )
            (root / "groups.tsv").write_bytes(b"\xef\xbb\xbfgroup\trecommended\n\nall\ttrue\n")
            out = root / "delta.tsv"
            result = self.invoke_cli(
                root, "--base-summary", "panel.tsv", "--new-summary", "panel.tsv",
                "--base-summary-filter", "_source_path=base", "--new-summary-filter", "_source_path=new",
                "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
                "--require-aggregate-summary-sum-delta", "count>=10", "--out", str(out),
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, f"{out}\n")
            self.assertEqual(result.stderr, "")
            rows = read_tsv(out)
            [pair] = [r for r in rows if r["row_type"] == "summary_metric" and r["source"] == "summary"]
            self.assertEqual((pair["seed"], pair["delta"]), ("id=a\tb\nc", "12"))
            [gate] = [r for r in rows if r["row_type"] == "aggregate_summary_sum_delta_requirement"]
            self.assertEqual(gate["status"], "ok")

    def test_invalid_run_inputs_preserve_output(self) -> None:
        oversized = b"x" * (csv.field_size_limit() + 1)
        for name, content, diagnostic in (
            ("new/mintx.report.tsv", b'count\t"42', "1: invalid TSV"),
            ("new/mintx.report.tsv", b'count\t"4"2\n', "1: invalid TSV"),
            ("new/mintx.report.tsv", b"metric\tvalue\ncount\t42\t0\n", "2: expected 2 columns, got 3"),
            ("base/mintx.eval.tsv", b'key\tvalue\nscore\t"42\n', "2: invalid TSV"),
            ("new/mintx.eval.tsv", b"score\t42\nother\t1\t2\n", "2: expected 2 columns, got 3"),
            ("new/mintx.report.tsv", b"metric\tvalue\tvalue\ncount\t2\t42\n", "1: duplicate header 'value'"),
            ("base/mintx.eval.tsv", b"\nvalue\tkey\tkey\n1\tother\trecall\n", "2: duplicate header 'key'"),
            ("new/mintx.report.tsv", b"metric\tn\tn\ncount\t2\t42\n", "1: duplicate header 'n'"),
            (
                "new/mintx.report.tsv",
                b"label\tqty\tmetric\tvalue\tqty\nfirst\t0\tother\t1\t0\ncount\t2\t\t\t42\n",
                "1: duplicate header 'qty'",
            ),
            ("new/mintx.eval.tsv", b"recall\t\xff\n", "invalid UTF-8"),
            ("base/mintx.report.tsv", b"count\t" + oversized, "field larger than field limit"),
        ):
            with self.subTest(name=name, diagnostic=diagnostic), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for side in ("base", "new"):
                    (root / side).mkdir()
                    (root / side / "mintx.report.tsv").write_bytes(b"count\t42\n")
                (root / name).write_bytes(content)
                out = root / "summary.tsv"
                out.write_bytes(b"previous summary\n")
                result = self.invoke_run_cli(root, "--require-new-report", "count=42", "--out", str(out))
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertIn(name, result.stderr)
                self.assertIn(diagnostic, result.stderr)
                self.assertEqual(out.read_bytes(), b"previous summary\n")

    def test_run_file_options_reject_directory_spellings(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            run = root / "new"
            (run / "d").mkdir(parents=True)
            (run / "d/data").write_bytes(b"count\t42\n")
            (run / "link").symlink_to("d/data")
            existing, absent = root / "keep.tsv", root / "absent.tsv"
            existing.write_bytes(b"keep")
            for option in ("--report-name", "--eval-name"):
                for name, out in (
                    ("d/data/", existing), ("link/.", absent), ("missing/", existing),
                    ("missing/..", absent), ("", existing),
                ):
                    with self.subTest(option=option, name=name):
                        result = self.invoke_run_cli(root, option, "d/data", option, name, "--out", str(out))
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, "")
                        self.assertNotIn("Traceback", result.stderr)
                        self.assertIn(f"argument {option}:", result.stderr)
                        self.assertIn(repr(name), result.stderr)
                        self.assertEqual(existing.read_bytes(), b"keep")
                        self.assertFalse(absent.exists())

    def test_run_metric_paths_distinguish_links_and_nonregular_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            run = root / "new"
            run.mkdir()
            (run / "data.tsv").write_text('value\tkey\n"two\nlines"\tnote\n42\tcount\n')
            (run / "linked.tsv").symlink_to("data.tsv")
            out = root / "summary.tsv"
            result = self.invoke_run_cli(
                root, "--report-name", "linked.tsv", "--eval-name", "linked.tsv",
                "--require-new-report", "note=two\nlines", "--eval-metric", "count", "--out", str(out),
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = read_tsv(out)
            metric = next(row for row in rows if row["row_type"] == "seed_metric" and row["source"] == "eval")
            self.assertEqual((metric["metric"], metric["new"]), ("count", "42"))
            requirement = next(row for row in rows if row["row_type"] == "new_report_requirement")
            self.assertEqual(requirement["new"], "two\nlines")

            (run / "directory").mkdir()
            os.mkfifo(run / "fifo")
            (run / "broken").symlink_to("absent")
            out.write_bytes(b"keep")
            for option in ("--report-name", "--eval-name"):
                for name, reason in (
                    ("directory", "not a regular file"),
                    ("fifo", "not a regular file"),
                    ("broken", "broken symlink"),
                    ("broken/data.tsv", "broken symlink"),
                ):
                    with self.subTest(option=option, name=name):
                        result = self.invoke_run_cli(root, option, name, "--out", str(out))
                        self.assertNotEqual(result.returncode, 0)
                        self.assertEqual(result.stdout, "")
                        self.assertEqual(result.stderr, f"new/{name}: {reason}\n")
                        self.assertEqual(out.read_bytes(), b"keep")

    def test_duplicate_run_metrics_rejected_before_writing_output(self) -> None:
        for name, content, line, metric in (
            ("new/mintx.report.tsv", "engine\tv3\nengine\tlong-consensus\n", 2, "engine"),
            ("base/mintx.eval.tsv", "value\tmetric\n\trecall\n\n0.5\trecall\n", 4, "recall"),
        ):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                path = root / name
                path.parent.mkdir()
                path.write_text(content)
                out = root / "summary.tsv"
                out.write_text("previous summary\n")
                result = self.invoke_run_cli(root, "--out", str(out))
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertIn(f"{name}:{line}: duplicate metric {metric!r}", result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertEqual(out.read_text(), "previous summary\n")

    def test_duplicate_run_selections_cannot_inflate_report_sum(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                (root / side).mkdir()
                (root / side / "mintx.report.tsv").write_text("count\t1\n")
            for extra in (("--seeds", "1,1"), ("--seed", " 1 "), ("--report-metric", "count")):
                with self.subTest(extra=extra):
                    result = self.invoke_run_cli(
                        root, "--report-metric", "count", *extra, "--require-new-report-sum", "count>=2",
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                    metric, mean, total, gate = [row for row in rows if row["source"] == "report"]
                    self.assertEqual(metric["seed"], "1")
                    self.assertEqual((mean["new"], total["new"], gate["new"]), ("1", "1", "1"))
                    self.assertEqual(gate["status"], "failed")
                    self.assertEqual(gate["note"], "min_new_sum=2;base_seen=1;new_seen=1;expected=1")

    def test_report_sum_requires_only_a_finite_candidate_total(self) -> None:
        for base, new, total, ratio, aggregate_status, gate_status, code in (
            ("1", "1e308", "", "", "partial", "failed", 1),
            ("1e308", "2", "4", "", "partial", "ok", 0),
            ("-1e308", "1", "2", "", "partial", "failed", 1),
            ("", "2", "4", "", "partial", "ok", 0),
            ("0", "2", "4", "", "ok", "ok", 0),
            ("1e-310", "2", "4", "", "ok", "ok", 0),
            ("1", "0", "0", "0", "ok", "failed", 1),
            ("1", "2", "4", "2", "ok", "ok", 0),
        ):
            with self.subTest(base=base, new=new), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for seed in ("1", "2"):
                    for side, value in (("base", base), ("new", new)):
                        run = root / f"{side}-{seed}"
                        run.mkdir()
                        (run / "mintx.report.tsv").write_text(f"count\t{value}\n")
                result = self.invoke_cli(
                    root, "--base-pattern", "base-{seed}", "--new-pattern", "new-{seed}",
                    "--variant", ".", "--seeds", "1,2", "--require-new-report-sum", "count>=3",
                )
                self.assertEqual(result.returncode, code, result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                mean, summed, gate = [r for r in rows if r["metric"] == "count" and not r["seed"]]
                self.assertEqual((mean["status"], summed["status"]), (aggregate_status, aggregate_status))
                self.assertEqual(gate["row_type"], "new_report_sum_requirement")
                self.assertEqual((summed["new"], gate["new"], gate["status"]), (total, total, gate_status))
                self.assertEqual((mean["ratio"], summed["ratio"], gate["ratio"]), (ratio,) * 3)

    def test_repeated_report_sum_uses_strongest_minimum(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                (root / side).mkdir()
                (root / side / "mintx.report.tsv").write_text("count\t1\n")
            for first, second, minimum, status, code in (
                (5, 1, 5, "failed", 1),
                (1, 5, 5, "failed", 1),
                (1, 1, 1, "ok", 0),
            ):
                with self.subTest(first=first, second=second):
                    result = self.invoke_run_cli(
                        root, "--require-new-report-sum", f"count>={first}",
                        "--require-new-report-sum", f"count>={second}",
                    )
                    self.assertEqual(result.returncode, code, result.stderr)
                    rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                    (gate,) = [r for r in rows if r["row_type"] == "new_report_sum_requirement"]
                    self.assertEqual((gate["metric"], gate["new"], gate["status"]), ("count", "1", status))
                    self.assertEqual(gate["note"], f"min_new_sum={minimum};base_seen=1;new_seen=1;expected=1")

    def test_conflicting_report_values_rejected_before_writing_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "new").mkdir()
            (root / "new" / "mintx.report.tsv").write_text("engine\tv1\n")
            out = root / "summary.tsv"
            out.write_text("previous summary\n")
            result = self.invoke_run_cli(
                root, "--require-new-report", "engine=v2", "--require-new-report", "engine=v1",
                "--out", str(out),
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertNotIn("Traceback", result.stderr)
            for text in ("conflicting", "--require-new-report", "engine", "v2", "v1"):
                self.assertIn(text, result.stderr)
            self.assertEqual(out.read_text(), "previous summary\n")

    def test_duplicate_report_requirement_with_summary_filter_overrides(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                write_summary_tsv(
                    root / f"{side}.tsv",
                    [{"tool": side, "report_engine": "v1"}, {"tool": "other", "report_engine": "v2"}],
                )
            result = self.invoke_cli(
                root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                "--summary-filter", "tool=unused", "--summary-filter", "tool=base",
                "--new-summary-filter", "tool=unused", "--new-summary-filter", "tool=new",
                "--require-new-report", "engine=v1", "--require-new-report", "engine=v1",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
            (gate,) = [r for r in rows if r["row_type"] == "new_report_requirement"]
            self.assertEqual((gate["metric"], gate["new"], gate["status"]), ("engine", "v1", "ok"))

    def test_identical_group_labels_keep_all_four_requirements_independent(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            label = "a=X,b=Y,b=Z"
            option = "--variant-delta-summary-filter"
            groups = []
            for a, b, order, minimum in (("X,b=Y", "Z", "1", "5"), ("X", "Y,b=Z", "2", "8")):
                groups.append({
                    "group": label, "recommended": "true", "next_replay_order": order,
                    "summary_filters": f"{option} a={a} {option} b={b}",
                    "required_report_sum": f"count>={minimum}",
                    "required_eval_sum_delta": f"score>={minimum}",
                    "required_summary_sum_delta": f"gain>={minimum}",
                    "candidate_delta_gate": f"effect>={minimum}",
                })
            write_summary_tsv(root / "groups.tsv", groups)
            for side, values in (("base", ["0", "0", "0"]), ("new", ["1", "4", "5"])):
                write_summary_tsv(root / f"{side}.tsv", [
                    {"id": str(i), "a": "X,b=Y" if i == 0 else "X", "b": "Z" if i == 0 else "Y,b=Z",
                     "report_count": value, "eval_score": value, "gain": value, "effect": value}
                    for i, value in enumerate(values)
                ])
            result = self.invoke_cli(
                root, "--base-summary", "base.tsv", "--new-summary", "new.tsv", "--summary-key", "id",
                "--summary-filter-groups", "groups.tsv", "--require-summary-filter-group-candidate-delta-gates",
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertEqual(result.stderr, "")
            rows = list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))
            audits = [r for r in rows if r["row_type"] == "summary_filter_group"]
            self.assertEqual(
                [(r["seed"], r["summary_filter_group_replay_order"], r["summary_filter_group_required_report_sum"])
                 for r in audits],
                [(label, "1", "count>=5"), (label, "2", "count>=8")],
            )
            # A pooled sum of 10 would pass both thresholds for every metric.
            for metric in ("count", "score", "gain", "effect"):
                with self.subTest(metric=metric):
                    gates = [r for r in rows if r["row_type"].endswith("_requirement") and r["metric"] == metric]
                    self.assertEqual(
                        [(r["seed"], r["new"], r["status"]) for r in gates],
                        [(label, "1", "failed"), (label, "9", "ok")],
                    )
                    self.assertIn(">=5;" if metric != "count" else "min_new_sum=5;", gates[0]["note"])
                    self.assertIn(">=8;" if metric != "count" else "min_new_sum=8;", gates[1]["note"])
                    self.assertIn("base_seen=1;new_seen=1;expected=1", gates[0]["note"])
                    self.assertIn("base_seen=2;new_seen=2;expected=2", gates[1]["note"])

    def test_strongest_report_sum_minimum_is_per_summary_filter_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summaries = [{"id": key, "report_count": "2"} for key in ("a", "b")]
            for side in ("base", "new"):
                write_summary_tsv(root / f"{side}.tsv", summaries)
            write_summary_tsv(
                root / "groups.tsv",
                [
                    {"group": "id=a", "recommended": "true", "required_report_sum": "count>=10;count>=2"},
                    {"group": "id=b", "recommended": "true", "required_report_sum": "count>=2;count>=2"},
                ],
            )
            result = self.invoke_cli(
                root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
            gates = [r for r in rows if r["row_type"] == "summary_filter_group_report_sum_requirement"]
            counts = ";base_seen=1;new_seen=1;expected=1"
            self.assertCountEqual(
                [(r["seed"], r["status"], r["note"]) for r in gates],
                [("id=a", "failed", "min_new_sum=10" + counts), ("id=b", "ok", "min_new_sum=2" + counts)],
            )

    def test_run_selections_keep_first_seen_order_and_distinct_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed in ("1", "2", "3"):
                for side, value in (("base", "0"), ("new", seed)):
                    run = root / f"{side}-{seed}"
                    run.mkdir()
                    (run / "mintx.eval.tsv").write_text(f"score\t{value}\ncount\t1\n")
                    (run / "mintx.report.tsv").write_text("count\t1\n")
            result = self.invoke_cli(
                root, "--base-pattern", "base-{seed}", "--new-pattern", "new-{seed}", "--variant", ".",
                "--seed", "3", "--seeds", " 1,3,,1 ", "--seed", " 3 ", "--seeds", "2,3",
                "--eval-metric", "score", "--eval-metric", "count", "--eval-metric", "score",
                "--report-metric", "count", "--report-metric", "count",
                "--require-new-report-sum", "count>=3",
                "--require-aggregate-eval-sum-delta", "score>=6",
                "--require-aggregate-eval-sum-delta", "score<=6",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            metrics = [("eval", "score"), ("eval", "count"), ("report", "count")]
            self.assertEqual(
                [(r["seed"], r["source"], r["metric"]) for r in rows if r["row_type"] == "seed_metric"],
                [(seed, source, metric) for seed in ("3", "1", "2") for source, metric in metrics],
            )
            gates = [r for r in rows if r["row_type"].endswith("_requirement")]
            self.assertEqual([r["new"] for r in gates], ["3", "6", "6"])
            counts = ";base_seen=3;new_seen=3;expected=3"
            self.assertEqual(
                [r["note"] for r in gates],
                ["min_new_sum=3" + counts, "require_delta>=6" + counts, "require_delta<=6" + counts],
            )

    def test_summary_metric_precedence_is_per_pair_and_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "base.tsv").write_text(
                "id\tscore\teval_score\treport_score\taux\n"
                "b\t2\t12\t22\t32\n"
                "a\t1\t11\t21\t31\n"
            )
            (root / "new.tsv").write_text(
                "id\treport_score\teval_score\tscore\n"
                "a\t23\t13\t3\n"
                "b\t\t14\t4\n"
            )
            result = self.invoke_cli(
                root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                "--summary-key", "id", "--eval-metric", "score", "--eval-metric", "aux",
                "--report-metric", "score", "--report-metric", "eval_score",
                "--summary-metric", "score", "--require-new-report", "score=",
            )
            self.assertEqual(result.returncode, 1, result.stderr)
            rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
            self.assertEqual(
                [(r["seed"], r["source"], r["metric"], r["base"], r["new"], r["status"])
                 for r in rows if r["row_type"] == "summary_metric"],
                [
                    ("id=a", "eval", "score", "11", "13", "ok"),
                    ("id=a", "eval", "aux", "31", "", "missing"),
                    ("id=a", "report", "score", "21", "23", "ok"),
                    ("id=a", "report", "eval_score", "11", "13", "ok"),
                    ("id=a", "summary", "score", "1", "3", "ok"),
                    ("id=b", "eval", "score", "12", "14", "ok"),
                    ("id=b", "eval", "aux", "32", "", "missing"),
                    ("id=b", "report", "score", "22", "", "missing"),
                    ("id=b", "report", "eval_score", "12", "14", "ok"),
                    ("id=b", "summary", "score", "2", "4", "ok"),
                ],
            )
            gates = [r for r in rows if r["row_type"] == "new_report_requirement"]
            self.assertEqual(
                [(r["seed"], r["new"], r["status"]) for r in gates],
                [("id=a", "23", "failed"), ("id=b", "", "ok")],
            )

    def test_summary_selections_count_each_pair_once_per_source_and_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side, value in (("base", "0"), ("new", "1")):
                values = {"eval_score": value, "report_count": value, "score": value, "aux": value}
                write_summary_tsv(root / f"{side}.tsv", [dict(values, id=key) for key in ("a", "b")])
            write_summary_tsv(
                root / "groups.tsv",
                [
                    {"group": "all", "recommended": "true", "required_report_sum": "count>=2"},
                    {"group": "id=a", "recommended": "true", "required_report_sum": "count>=1"},
                ],
            )
            metrics = [
                ("eval", "score"), ("report", "count"), ("report", "aux"),
                ("summary", "score"), ("summary", "aux"),
            ]
            for minimum, status, code in ((2, "ok", 0), (3, "failed", 1)):
                with self.subTest(minimum=minimum):
                    result = self.invoke_cli(
                        root, "--base-summary", "base.tsv", "--new-summary", "new.tsv",
                        "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
                        "--eval-metric", "score", "--eval-metric", "score",
                        "--report-metric", "count", "--report-metric", "aux", "--report-metric", "count",
                        "--summary-metric", "score", "--summary-metric", "aux", "--summary-metric", "score",
                        "--require-new-report-sum", f"count>={minimum}",
                        "--require-aggregate-eval-sum-delta", "score>=2",
                        "--require-aggregate-summary-sum-delta", "score<=2",
                    )
                    self.assertEqual(result.returncode, code, result.stderr)
                    rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
                    pairs = [r for r in rows if r["row_type"] == "summary_metric"]
                    self.assertEqual(
                        [(r["seed"], r["source"], r["metric"]) for r in pairs],
                        [(key, source, metric) for key in ("id=a", "id=b") for source, metric in metrics],
                    )
                    totals = [r for r in rows if r["row_type"] == "aggregate_sum"]
                    self.assertCountEqual([(r["source"], r["metric"]) for r in totals], metrics)
                    for row in totals:
                        self.assertEqual((row["base"], row["new"], row["delta"]), ("0", "2", "2"))
                        self.assertEqual(row["note"], "base_seen=2;new_seen=2;expected=2")
                    (gate,) = [r for r in rows if r["row_type"] == "new_report_sum_requirement"]
                    self.assertEqual((gate["new"], gate["status"]), ("2", status))
                    groups = [
                        r for r in rows if r["row_type"] == "summary_filter_group_report_sum_requirement"
                    ]
                    self.assertCountEqual(
                        [(r["seed"], r["new"], r["status"]) for r in groups],
                        [("all", "2", "ok"), ("id=a", "1", "ok")],
                    )

    def test_summary_and_group_sum_gates_reject_overflow(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            group = {
                "group": "all",
                "recommended": "true",
                "required_report_sum": "count>=3",
                "required_eval_sum_delta": "score<=0",
                "required_summary_sum_delta": "gain>=0",
                "candidate_delta_gate": "loss<=0",
            }
            write_summary_tsv(root / "groups.tsv", [group])
            for value, status, code in (("1e308", "failed", 1), ("2", "ok", 0)):
                with self.subTest(value=value):
                    base = {"eval_score": "0", "gain": "0", "loss": value}
                    new = {"eval_score": f"-{value}", "gain": value, "loss": "0", "report_count": value}
                    for side, data in (("base", base), ("new", new)):
                        write_summary_tsv(root / f"{side}.tsv", [dict(data, id=i) for i in ("a", "b")])
                    result = self.invoke_cli(
                        root, "--base-summary", "base.tsv", "--new-summary", "new.tsv", "--summary-key", "id",
                        "--summary-filter-groups", "groups.tsv",
                        "--require-summary-filter-group-candidate-delta-gates",
                        "--require-aggregate-eval-sum-delta", "score<=0",
                        "--require-aggregate-summary-sum-delta", "gain>=0",
                    )
                    self.assertEqual(result.returncode, code, result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                    gates = [r for r in rows if r["row_type"].endswith("_requirement")]
                    self.assertCountEqual(
                        [(r["seed"], r["metric"]) for r in gates],
                        [
                            ("", "score"), ("", "gain"), ("all", "count"),
                            ("all", "score"), ("all", "gain"), ("all", "loss"),
                        ],
                    )
                    for gate in gates:
                        self.assertEqual(gate["status"], status, gate)
                        if code:
                            self.assertEqual(gate["new" if gate["metric"] == "count" else "delta"], "")

    def test_summary_and_group_ratios_require_finite_baselines(self) -> None:
        for base, ratio, code in (("1e308", "", 1), ("-1e308", "", 1), ("-3", "-0.333333333333", 0)):
            with self.subTest(base=base), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_summary_tsv(root / "groups.tsv", [{
                    "group": "all", "recommended": "true", "required_report_sum": "count>=2",
                    "required_eval_sum_delta": "score>=0", "required_summary_sum_delta": "gain>=0",
                    "candidate_delta_gate": "effect>=0",
                }])
                for side, value in (("base", base), ("new", "1")):
                    data = {"report_count": value, "eval_score": value, "gain": value, "effect": value}
                    write_summary_tsv(root / f"{side}.tsv", [dict(data, id=i) for i in ("a", "b")])
                result = self.invoke_cli(
                    root, *SUMMARY_ARGS, "--summary-key", "id", "--summary-filter-groups", "groups.tsv",
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--require-new-report-sum", "count>=2",
                    "--require-aggregate-eval-sum-delta", "score>=0",
                    "--require-aggregate-summary-sum-delta", "gain>=0",
                )
                self.assertEqual(result.returncode, code, result.stderr)
                rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
                gates = [r for r in rows if r["row_type"].endswith("_requirement")]
                self.assertCountEqual(
                    [(r["seed"], r["metric"]) for r in gates],
                    [("", "count"), ("", "score"), ("", "gain"),
                     ("all", "count"), ("all", "score"), ("all", "gain"), ("all", "effect")],
                )
                aggregates = [r for r in rows if r["row_type"] in ("aggregate_mean", "aggregate_sum")]
                self.assertEqual(len(aggregates), 8)
                for row in aggregates + gates:
                    self.assertEqual(row["ratio"], ratio, row)
                for gate in gates:
                    self.assertEqual(gate["status"], "failed" if code and gate["metric"] != "count" else "ok")

    def test_invalid_tolerance_fails_before_reading_inputs_or_writing_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "delta.tsv"
            out.write_text("previous output\n")
            for extra in (
                ("--tolerance", "nan"), ("--tolerance", "inf"), ("--tolerance", "-inf"),
                ("--tolerance=1e999",), ("--tolerance=-0.01",), ("--tolerance", "-1e-12"),
            ):
                with self.subTest(extra=extra):
                    result = self.invoke_cli(
                        root, "--base-summary", "missing.tsv", "--new-summary", "also-missing.tsv",
                        *extra, "--out", str(out),
                    )
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertIn("argument --tolerance", result.stderr)
                    self.assertIn("finite", result.stderr)
                    self.assertIn("nonnegative", result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertEqual(result.stdout, "")
                    self.assertEqual(out.read_text(), "previous output\n")

    def test_eval_gate_respects_default_zero_and_finite_tolerance(self) -> None:
        for score, extra, code in (
            ("0.2", (), 1),
            ("0.2", ("--tolerance", "nan"), 2),
            ("0.2", ("--tolerance", "inf"), 2),
            ("0.2", ("--tolerance", "0.8"), 0),
            ("0.8999999999995", (), 0),
            ("0.8999999999995", ("--tolerance", "0"), 1),
        ):
            with self.subTest(score=score, extra=extra), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_run(root / "base", recall="0.9", uncontained="0", preset="none")
                write_run(root / "new", recall=score, uncontained="0", preset="none")
                result = self.invoke_run_cli(root, "--require-eval-nonnegative", "full_transcript_recall", *extra)
                self.assertEqual(result.returncode, code, result.stderr)

    def test_eval_delta_overflow_only_fails_requested_gates(self) -> None:
        for base, new, option, requirement in (
            ("-1e308", "1e308", "--require-eval-nonnegative", "score>=0"),
            ("1e308", "-1e308", "--require-eval-nonincreasing", "score<=0"),
        ):
            with self.subTest(option=option), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for side, value in (("base", base), ("new", new)):
                    (root / side).mkdir()
                    (root / side / "mintx.eval.tsv").write_text(f"score\t{value}\n")
                for args in ((), (option, "score"), ("--require-aggregate-eval-sum-delta", requirement)):
                    with self.subTest(args=args):
                        result = self.invoke_run_cli(root, "--eval-metric", "score", *args)
                        self.assertEqual(result.returncode, 1 if args else 0, result.stderr)
                        self.assertNotIn("Traceback", result.stderr)
                        rows = csv.DictReader(result.stdout.splitlines(), delimiter="\t")
                        scores = [r for r in rows if r["metric"] == "score"]
                        expected = [
                            ("seed_metric", "missing"),
                            ("aggregate_mean", "partial"),
                            ("aggregate_sum", "partial"),
                        ]
                        if requirement in args:
                            expected.append(("aggregate_eval_sum_delta_requirement", "failed"))
                        self.assertEqual([(r["row_type"], r["status"]) for r in scores], expected)
                        self.assertTrue(all(r["delta"] == "" for r in scores))
                        self.assertTrue(all(r["ratio"] == "-1" for r in scores))

    def test_default_metrics_include_partial_interval_recovery(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(
                root / "base-31" / "memory",
                recall="0.5",
                uncontained="2",
                preset="none",
                interval_50="0.7",
                interval_75="0.6",
                partial="4",
            )
            write_run(
                root / "new-31" / "memory",
                recall="0.6",
                uncontained="2",
                preset="none",
                interval_50="0.8",
                interval_75="0.7",
                partial="3",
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
                    "31",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            by_key = {(row["row_type"], row["seed"], row["source"], row["metric"]): row for row in rows}
            interval50 = by_key[("seed_metric", "31", "eval", "interval_covered_50_recall")]
            self.assertEqual(interval50["base"], "0.7")
            self.assertEqual(interval50["new"], "0.8")
            self.assertEqual(interval50["delta"], "0.1")
            interval75 = by_key[("seed_metric", "31", "eval", "interval_covered_75_recall")]
            self.assertEqual(interval75["delta"], "0.1")
            partial = by_key[("seed_metric", "31", "eval", "partial_interval_transcripts")]
            self.assertEqual(partial["delta"], "-1")

    def test_summarizes_per_seed_and_aggregate_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "memory", recall="0.8", uncontained="2", preset="none")
            write_run(
                root / "new-31" / "memory",
                recall="0.8",
                uncontained="1",
                preset="guarded-isolated",
                pruned="1",
            )
            write_run(root / "base-37" / "memory", recall="0.7", uncontained="4", preset="none")
            write_run(
                root / "new-37" / "memory",
                recall="0.75",
                uncontained="4",
                preset="guarded-isolated",
                pruned="0",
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
                    "--seeds",
                    "31,37",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--report-metric",
                    "component_prune_exact_delete_preset",
                    "--report-metric",
                    "component_path_exact_delete_pruned_paths",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-eval-nonincreasing",
                    "uncontained_contigs",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--require-new-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            by_key = {(row["row_type"], row["seed"], row["source"], row["metric"]): row for row in rows}
            seed31_uncontained = by_key[("seed_metric", "31", "eval", "uncontained_contigs")]
            self.assertEqual(seed31_uncontained["delta"], "-1")

            mean_recall = by_key[("aggregate_mean", "", "eval", "full_transcript_recall")]
            self.assertEqual(mean_recall["base"], "0.75")
            self.assertEqual(mean_recall["new"], "0.775")
            self.assertEqual(mean_recall["delta"], "0.025")

            sum_pruned = by_key[
                ("aggregate_sum", "", "report", "component_path_exact_delete_pruned_paths")
            ]
            self.assertEqual(sum_pruned["base"], "0")
            self.assertEqual(sum_pruned["new"], "1")
            self.assertEqual(sum_pruned["delta"], "1")

            requirements = [
                row for row in rows if row["row_type"] == "new_report_requirement"
            ]
            self.assertEqual([row["status"] for row in requirements], ["ok", "ok"])
            sum_requirement = next(
                row for row in rows if row["row_type"] == "new_report_sum_requirement"
            )
            self.assertEqual(sum_requirement["status"], "ok")
            self.assertEqual(sum_requirement["new"], "1")
            self.assertEqual(sum_requirement["note"], "min_new_sum=1;base_seen=2;new_seen=2;expected=2")

    def test_fails_on_quality_regression_or_missing_required_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "memory", recall="0.8", uncontained="2", preset="none")
            write_run(root / "new-31" / "memory", recall="0.79", uncontained="3", preset="none")

            out = root / "summary.tsv"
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
                    "--eval-metric",
                    "full_transcript_recall",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-eval-nonincreasing",
                    "uncontained_contigs",
                    "--require-aggregate-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--out",
                    str(out),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            requirement = next(row for row in rows if row["row_type"] == "new_report_requirement")
            self.assertEqual(requirement["status"], "failed")

    def test_fails_when_required_report_sum_does_not_fire(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "memory", recall="0.8", uncontained="2", preset="none")
            write_run(root / "new-31" / "memory", recall="0.8", uncontained="2", preset="guarded-isolated")

            out = root / "summary.tsv"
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
                    "--eval-metric",
                    "full_transcript_recall",
                    "--report-metric",
                    "component_prune_exact_delete_preset",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--require-new-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--out",
                    str(out),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            requirement = next(row for row in rows if row["row_type"] == "new_report_sum_requirement")
            self.assertEqual(requirement["status"], "failed")
            self.assertEqual(requirement["new"], "0")
            self.assertEqual(requirement["note"], "min_new_sum=1;base_seen=1;new_seen=1;expected=1")

    def test_summarizes_single_row_compare_summaries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-summary.tsv"
            new = root / "new-summary.tsv"
            write_summary_tsv(
                base,
                [
                    {
                        "tool": "mintx",
                        "eval_full_transcript_recall": "0.8",
                        "eval_uncontained_contigs": "2",
                        "report_component_prune_exact_delete_preset": "none",
                        "report_component_path_exact_delete_pruned_paths": "0",
                    }
                ],
            )
            write_summary_tsv(
                new,
                [
                    {
                        "tool": "mintx",
                        "eval_full_transcript_recall": "0.8",
                        "eval_uncontained_contigs": "1",
                        "report_component_prune_exact_delete_preset": "guarded-isolated",
                        "report_component_path_exact_delete_pruned_paths": "1",
                    }
                ],
            )

            out = root / "summary-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-label",
                    "seed31",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--report-metric",
                    "component_prune_exact_delete_preset",
                    "--report-metric",
                    "component_path_exact_delete_pruned_paths",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-eval-nonincreasing",
                    "uncontained_contigs",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            by_key = {(row["row_type"], row["seed"], row["source"], row["metric"]): row for row in rows}
            uncontained = by_key[("summary_metric", "seed31", "eval", "uncontained_contigs")]
            self.assertEqual(uncontained["delta"], "-1")
            preset = by_key[
                ("summary_metric", "seed31", "report", "component_prune_exact_delete_preset")
            ]
            self.assertEqual(preset["status"], "different")
            requirement = next(row for row in rows if row["row_type"] == "new_report_requirement")
            self.assertEqual(requirement["status"], "ok")

    def test_pairs_multi_row_summaries_by_key_and_filters(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            write_summary_tsv(
                base,
                [
                    summary_panel_row("sample-a", "1", "mintx", "0.8", "2", "none"),
                    summary_panel_row("sample-a", "1", "rnaspades", "0.6", "4", "none"),
                    summary_panel_row("sample-b", "2", "mintx", "0.7", "3", "none"),
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_panel_row("sample-a", "1", "mintx", "0.8", "1", "guarded-isolated"),
                    summary_panel_row("sample-b", "2", "mintx", "0.71", "3", "guarded-isolated"),
                    summary_panel_row("sample-b", "2", "rnaspades", "0.6", "4", "none"),
                ],
            )

            out = root / "panel-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--report-metric",
                    "component_prune_exact_delete_preset",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-eval-nonincreasing",
                    "uncontained_contigs",
                    "--require-aggregate-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric" and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1", "panel_id=sample-b;seed=2"})
            mean_recall = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_mean"
                and row["source"] == "eval"
                and row["metric"] == "full_transcript_recall"
            )
            self.assertEqual(mean_recall["base"], "0.75")
            self.assertEqual(mean_recall["new"], "0.755")
            self.assertEqual(mean_recall["delta"], "0.005")
            aggregate_drop = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_eval_sum_delta_requirement"
                and row["metric"] == "uncontained_contigs"
            )
            self.assertEqual(aggregate_drop["status"], "ok")
            self.assertEqual(aggregate_drop["base"], "5")
            self.assertEqual(aggregate_drop["new"], "4")
            self.assertEqual(aggregate_drop["delta"], "-1")
            self.assertEqual(aggregate_drop["note"], "require_delta<=-1;base_seen=2;new_seen=2;expected=2")

            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--require-aggregate-eval-sum-delta",
                    "uncontained_contigs<=-2",
                    "--out",
                    str(root / "panel-delta-failed.tsv"),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(failed.returncode, 1)
            failed_rows = read_tsv(root / "panel-delta-failed.tsv")
            failed_requirement = next(
                row
                for row in failed_rows
                if row["row_type"] == "aggregate_eval_sum_delta_requirement"
            )
            self.assertEqual(failed_requirement["status"], "failed")
            self.assertEqual(failed_requirement["delta"], "-1")

    def test_summary_mode_derives_full_recovery_gap_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            write_summary_tsv(
                base,
                [
                    full_recovery_row("sample-a", "1", "mintx", "0.4", "0.8", "0.6", "0.9"),
                    full_recovery_row("sample-b", "2", "mintx", "0.6", "0.75", "0.7", "0.95"),
                ],
            )
            write_summary_tsv(
                new,
                [
                    full_recovery_row("sample-a", "1", "mintx", "0.5", "0.78", "0.7", "0.91"),
                    full_recovery_row("sample-b", "2", "mintx", "0.62", "0.74", "0.73", "0.96"),
                ],
            )

            out = root / "panel-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--require-eval-nonincreasing",
                    "full_interval_or_truth_contained_coverage_gap",
                    "--require-aggregate-eval-sum-delta",
                    "full_interval_or_truth_contained_coverage_gap<=-0.1",
                    "--eval-metric",
                    "full_interval_or_truth_contained_conversion_rate",
                    "--eval-metric",
                    "full_transcript_kmer_coverage_gap",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            by_key = {(row["row_type"], row["seed"], row["source"], row["metric"]): row for row in rows}
            gap = by_key[
                (
                    "summary_metric",
                    "panel_id=sample-a;seed=1",
                    "eval",
                    "full_interval_or_truth_contained_coverage_gap",
                )
            ]
            self.assertEqual(gap["base"], "0.4")
            self.assertEqual(gap["new"], "0.28")
            self.assertEqual(gap["delta"], "-0.12")
            conversion = by_key[
                (
                    "summary_metric",
                    "panel_id=sample-a;seed=1",
                    "eval",
                    "full_interval_or_truth_contained_conversion_rate",
                )
            ]
            self.assertEqual(conversion["base"], "0.5")
            self.assertEqual(conversion["new"], "0.641025641026")
            kmer_gap = by_key[
                (
                    "summary_metric",
                    "panel_id=sample-a;seed=1",
                    "eval",
                    "full_transcript_kmer_coverage_gap",
                )
            ]
            self.assertEqual(kmer_gap["base"], "0.3")
            self.assertEqual(kmer_gap["new"], "0.21")
            aggregate_gap = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_eval_sum_delta_requirement"
                and row["metric"] == "full_interval_or_truth_contained_coverage_gap"
            )
            self.assertEqual(aggregate_gap["status"], "ok")
            self.assertEqual(aggregate_gap["base"], "0.55")
            self.assertEqual(aggregate_gap["new"], "0.4")
            self.assertEqual(aggregate_gap["delta"], "-0.15")

            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--require-aggregate-eval-sum-delta",
                    "full_interval_or_truth_contained_coverage_gap<=-0.2",
                    "--out",
                    str(root / "panel-delta-failed.tsv"),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(failed.returncode, 1)
            failed_rows = read_tsv(root / "panel-delta-failed.tsv")
            failed_requirement = next(
                row
                for row in failed_rows
                if row["row_type"] == "aggregate_eval_sum_delta_requirement"
            )
            self.assertEqual(failed_requirement["status"], "failed")
            self.assertEqual(failed_requirement["delta"], "-0.15")

    def test_summary_mode_gates_raw_summary_backlog_delta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            write_summary_tsv(
                base,
                [
                    summary_backlog_row("sample-a", "1", "mintx", "12", "3"),
                    summary_backlog_row("sample-b", "2", "mintx", "8", "2"),
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_backlog_row("sample-a", "1", "mintx", "10", "4"),
                    summary_backlog_row("sample-b", "2", "mintx", "7", "1"),
                ],
            )

            out = root / "panel-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--summary-metric",
                    "recall_failure_completion_extend_transcripts",
                    "--require-aggregate-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-3",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            metric = next(
                row
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["source"] == "summary"
                and row["metric"] == "recall_failure_completion_extend_transcripts"
                and row["seed"] == "panel_id=sample-a;seed=1"
            )
            self.assertEqual(metric["delta"], "-2")
            requirement = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            )
            self.assertEqual(requirement["status"], "ok")
            self.assertEqual(requirement["source"], "summary")
            self.assertEqual(requirement["base"], "20")
            self.assertEqual(requirement["new"], "17")
            self.assertEqual(requirement["delta"], "-3")

            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--require-aggregate-summary-sum-delta",
                    "recall_failure_completion_stitch_bridge_transcripts<=-2",
                    "--out",
                    str(root / "panel-delta-failed.tsv"),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(failed.returncode, 1)
            failed_rows = read_tsv(root / "panel-delta-failed.tsv")
            failed_requirement = next(
                row
                for row in failed_rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            )
            self.assertEqual(failed_requirement["status"], "failed")
            self.assertEqual(failed_requirement["delta"], "0")

    def test_filters_summary_pairs_to_passing_report_sum_groups(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            groups = root / "report-sum-groups.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "none", "0"
                    ),
                    summary_group_panel_row(
                        "sample-b", "2", "yeast", "mintx", "0.7", "3", "none", "0"
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.81",
                        "1",
                        "guarded-isolated",
                        "1",
                    ),
                    summary_group_panel_row(
                        "sample-b",
                        "2",
                        "yeast",
                        "mintx",
                        "0.7",
                        "3",
                        "guarded-isolated",
                        "0",
                    ),
                ],
            )
            write_summary_tsv(
                groups,
                [
                    {
                        "group": "species=arabidopsis",
                        "metric": "component_path_exact_delete_pruned_paths",
                        "passes_min_sum": "true",
                    },
                    {
                        "group": "species=yeast",
                        "metric": "component_path_exact_delete_pruned_paths",
                        "passes_min_sum": "false",
                    },
                ],
            )

            out = root / "panel-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(groups),
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--report-metric",
                    "component_path_exact_delete_pruned_paths",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-new-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1"})
            sum_requirement = next(
                row for row in rows if row["row_type"] == "new_report_sum_requirement"
            )
            self.assertEqual(sum_requirement["status"], "ok")
            self.assertEqual(sum_requirement["new"], "1")
            audit = next(row for row in rows if row["row_type"] == "summary_filter_group")
            self.assertEqual(audit["seed"], "species=arabidopsis")
            self.assertEqual(audit["source"], "summary")
            self.assertEqual(audit["metric"], "report_sum_group")
            self.assertEqual(audit["status"], "ok")
            self.assertEqual(audit["base_path"], str(groups))
            self.assertEqual(
                audit["note"],
                "--summary-filter species=arabidopsis;"
                "candidate_delta_gates=0;"
                "required_eval_sum_deltas=0;"
                "required_report_sums=0;"
                "required_summary_sum_deltas=0",
            )

    def test_fails_when_summary_filter_groups_have_no_passing_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            groups = root / "report-sum-groups.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "none", "0"
                    )
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.8",
                        "2",
                        "guarded-isolated",
                        "0",
                    )
                ],
            )
            write_summary_tsv(
                groups,
                [
                    {
                        "group": "species=arabidopsis",
                        "metric": "component_path_exact_delete_pruned_paths",
                        "passes_min_sum": "false",
                    }
                ],
            )

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter-groups",
                    str(groups),
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(root / "panel-delta.tsv"),
                ],
                check=False,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(result.returncode, 1)
            self.assertIn("summary filter groups contain no passing groups", result.stderr)

    def test_summary_filter_groups_accept_recommended_partial_completion_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "partial-recommendations.tsv"
            write_summary_tsv(
                base,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.8",
                            "2",
                            "none",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "2"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "2",
                            "yeast",
                            "mintx",
                            "0.7",
                            "3",
                            "none",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.82",
                            "2",
                            "partial-probe",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "1"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "2",
                            "yeast",
                            "mintx",
                            "0.68",
                            "3",
                            "partial-probe",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "completion_family": "extend",
                        "next_replay_phase": "guarded_terminal_extend",
                        "next_replay_order": "1",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "false",
                        "completion_family": "stitch_bridge",
                    },
                ],
            )

            out = root / "partial-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1"})
            audit = next(row for row in rows if row["row_type"] == "summary_filter_group")
            self.assertEqual(audit["seed"], "species=arabidopsis")
            self.assertEqual(audit["base_path"], str(recommendations))
            self.assertEqual(audit["summary_filter_group_paths"], str(recommendations))
            self.assertEqual(
                audit["summary_filter_group_replay_phase"],
                "guarded_terminal_extend",
            )
            self.assertEqual(audit["summary_filter_group_replay_order"], "1")
            self.assertEqual(
                audit["note"],
                "--summary-filter species=arabidopsis;"
                "candidate_delta_gates=1;"
                "required_eval_sum_deltas=0;"
                "required_report_sums=0;"
                "required_summary_sum_deltas=0",
            )
            requirement = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            )
            self.assertEqual(requirement["seed"], "species=arabidopsis")
            self.assertEqual(requirement["metric"], "recall_failure_completion_extend_transcripts")
            self.assertEqual(requirement["status"], "ok")
            self.assertEqual(requirement["delta"], "-1")
            self.assertEqual(requirement["base_path"], str(recommendations))

    def test_summary_filter_group_audits_sort_by_replay_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "partial-recommendations.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "alpha", "mintx", "0.8", "2", "none", "0"
                    ),
                    summary_group_panel_row(
                        "sample-b", "2", "zeta", "mintx", "0.7", "3", "none", "0"
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "alpha", "mintx", "0.82", "2", "probe", "0"
                    ),
                    summary_group_panel_row(
                        "sample-b", "2", "zeta", "mintx", "0.72", "3", "probe", "0"
                    ),
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=alpha",
                        "recommended": "true",
                        "next_replay_phase": "boundary_join_bridge",
                        "next_replay_order": "3",
                    },
                    {
                        "group": "species=zeta",
                        "recommended": "true",
                        "next_replay_phase": "guarded_terminal_extend",
                        "next_replay_order": "1",
                    },
                ],
            )

            out = root / "replay-order-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            audits = [
                row for row in read_tsv(out) if row["row_type"] == "summary_filter_group"
            ]
            self.assertEqual(
                [row["seed"] for row in audits],
                ["species=zeta", "species=alpha"],
            )
            self.assertEqual(
                [row["summary_filter_group_replay_order"] for row in audits],
                ["1", "3"],
            )

    def test_summary_filter_groups_filter_by_compare_variant_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            plan = root / "post-prefix-plan.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "default", "0"
                    )
                    | {
                        "compare_variant": "default",
                        "recall_failure_completion_extend_transcripts": "2",
                    },
                    summary_group_panel_row(
                        "sample-b", "2", "yeast", "mintx", "0.8", "2", "default", "0"
                    )
                    | {
                        "compare_variant": "default",
                        "recall_failure_completion_extend_transcripts": "5",
                    },
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.82",
                        "2",
                        "postprefix-arabidopsis",
                        "0",
                    )
                    | {
                        "compare_variant": "postprefix-arabidopsis",
                        "recall_failure_completion_extend_transcripts": "1",
                    },
                    summary_group_panel_row(
                        "sample-b",
                        "2",
                        "yeast",
                        "mintx",
                        "0.82",
                        "2",
                        "postprefix-arabidopsis",
                        "0",
                    )
                    | {
                        "compare_variant": "postprefix-arabidopsis",
                        "recall_failure_completion_extend_transcripts": "5",
                    },
                ],
            )
            write_summary_tsv(
                plan,
                [
                    {
                        "group": "species=arabidopsis",
                        "compare_variant": "postprefix arabidopsis",
                        "recommended": "true",
                        "next_recommendation_stage": "read_terminal_candidate_recommendations",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                    {
                        "group": "species=yeast",
                        "compare_variant": "postprefix_yeast",
                        "recommended": "true",
                        "next_recommendation_stage": "read_terminal_candidate_recommendations",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                ],
            )

            out = root / "variant-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--base-summary-filter",
                    "compare_variant=default",
                    "--new-summary-filter",
                    "compare_variant=postprefix-arabidopsis",
                    "--summary-filter-groups",
                    str(plan),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--summary-filter-group-compare-variant",
                    "postprefix-arabidopsis",
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            metric_groups = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(metric_groups, {"panel_id=sample-a;seed=1"})
            audit_groups = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_filter_group"
            }
            self.assertEqual(audit_groups, {"species=arabidopsis"})
            requirement = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            )
            self.assertEqual(requirement["seed"], "species=arabidopsis")
            self.assertEqual(requirement["status"], "ok")

    def test_summary_filter_group_next_stage_skips_mismatched_partial_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "partial-recommendations.tsv"
            write_summary_tsv(
                base,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.8",
                            "2",
                            "none",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "2"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "2",
                            "yeast",
                            "mintx",
                            "0.7",
                            "3",
                            "none",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.82",
                            "2",
                            "partial-probe",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "1"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "2",
                            "yeast",
                            "mintx",
                            "0.68",
                            "3",
                            "partial-probe",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "next_recommendation_stage": "read_terminal_candidate_recommendations",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "true",
                        "next_recommendation_stage": "read_terminal_mate_union_recommendations",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                ],
            )

            out = root / "stage-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1"})
            audits = [row for row in rows if row["row_type"] == "summary_filter_group"]
            self.assertEqual([row["seed"] for row in audits], ["species=arabidopsis"])

    def test_summary_filter_group_next_stage_uses_branch_provenance_stage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "read-terminal-rank1.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "none", "0"
                    ),
                    summary_group_panel_row(
                        "sample-b", "2", "yeast", "mintx", "0.7", "3", "none", "0"
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.82",
                        "2",
                        "readterm",
                        "0",
                    ),
                    summary_group_panel_row(
                        "sample-b",
                        "2",
                        "yeast",
                        "mintx",
                        "0.68",
                        "3",
                        "readterm",
                        "0",
                    ),
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "summary_filter_group_next_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_replay_phase": (
                            "guarded_terminal_extend"
                        ),
                        "summary_filter_group_replay_order": "1",
                        "summary_filter_group_paths": (
                            "partial.tsv;read-terminal-rank1.tsv"
                        ),
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "true",
                        "summary_filter_group_next_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                    },
                ],
            )

            out = root / "branch-stage-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1"})
            audits = [row for row in rows if row["row_type"] == "summary_filter_group"]
            self.assertEqual([row["seed"] for row in audits], ["species=arabidopsis"])
            self.assertEqual(
                audits[0]["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                audits[0]["summary_filter_group_replay_phase"],
                "guarded_terminal_extend",
            )
            self.assertEqual(audits[0]["summary_filter_group_replay_order"], "1")
            self.assertEqual(
                audits[0]["summary_filter_group_paths"],
                "partial.tsv;read-terminal-rank1.tsv",
            )

    def test_summary_filter_group_post_prefix_plan_keeps_stage_and_variant_scope(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            post_prefix_plan = root / "postprefix.variant_plan.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "none", "0"
                    ),
                    summary_group_panel_row(
                        "sample-b", "2", "yeast", "mintx", "0.7", "3", "none", "0"
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.83",
                        "2",
                        "postprefix",
                        "0",
                    ),
                    summary_group_panel_row(
                        "sample-b",
                        "2",
                        "yeast",
                        "mintx",
                        "0.68",
                        "3",
                        "postprefix",
                        "0",
                    ),
                ],
            )
            write_summary_tsv(
                post_prefix_plan,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "compare_variant": "postprefix_extend",
                        "summary_filter_group_next_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_replay_phase": (
                            "guarded_terminal_extend"
                        ),
                        "summary_filter_group_replay_order": "1",
                        "summary_filter_group_paths": (
                            "partial.tsv;postprefix.variant_plan.tsv"
                        ),
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "true",
                        "compare_variant": "postprefix_other",
                        "summary_filter_group_next_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_replay_phase": (
                            "guarded_terminal_extend"
                        ),
                        "summary_filter_group_replay_order": "1",
                    },
                ],
            )

            out = root / "postprefix-stage-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(post_prefix_plan),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--summary-filter-group-compare-variant",
                    "postprefix_extend",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1"})
            audits = [row for row in rows if row["row_type"] == "summary_filter_group"]
            self.assertEqual([row["seed"] for row in audits], ["species=arabidopsis"])
            self.assertEqual(
                audits[0]["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                audits[0]["summary_filter_group_replay_phase"],
                "guarded_terminal_extend",
            )
            self.assertEqual(audits[0]["summary_filter_group_replay_order"], "1")
            self.assertEqual(
                audits[0]["summary_filter_group_paths"],
                "partial.tsv;postprefix.variant_plan.tsv",
            )

    def test_summary_filter_group_rejects_conflicting_stage_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "conflicting-stage-rank1.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "none", "0"
                    )
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.82",
                        "2",
                        "readterm",
                        "0",
                    )
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "next_recommendation_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_next_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                    }
                ],
            )

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter-groups",
                    str(recommendations),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(root / "delta.tsv"),
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("conflicting stage metadata", result.stderr)
            self.assertIn("read_terminal_candidate_recommendations", result.stderr)
            self.assertIn("read_terminal_mate_union_recommendations", result.stderr)

    def test_summary_filter_group_required_report_sum_is_enforced(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "boundary-recommendations.tsv"
            write_summary_tsv(
                base,
                [
                    summary_group_panel_row(
                        "sample-a", "1", "arabidopsis", "mintx", "0.8", "2", "none", "0"
                    )
                    | {"report_component_path_boundary_join_patch_paths": "0"},
                    summary_group_panel_row(
                        "sample-b", "2", "yeast", "mintx", "0.7", "3", "none", "0"
                    )
                    | {"report_component_path_boundary_join_patch_paths": "0"},
                ],
            )
            write_summary_tsv(
                new,
                [
                    summary_group_panel_row(
                        "sample-a",
                        "1",
                        "arabidopsis",
                        "mintx",
                        "0.81",
                        "2",
                        "bjfit",
                        "0",
                    )
                    | {"report_component_path_boundary_join_patch_paths": "1"},
                    summary_group_panel_row(
                        "sample-b",
                        "2",
                        "yeast",
                        "mintx",
                        "0.69",
                        "3",
                        "bjfit",
                        "0",
                    )
                    | {"report_component_path_boundary_join_patch_paths": "0"},
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "threshold": "0.1",
                        "required_report_sum": "component_path_boundary_join_patch_paths>=1",
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "false",
                        "threshold": "0.1",
                        "required_report_sum": "component_path_boundary_join_patch_paths>=1",
                    },
                ],
            )

            out = root / "boundary-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            labels = {
                row["seed"]
                for row in rows
                if row["row_type"] == "summary_metric"
                and row["metric"] == "full_transcript_recall"
            }
            self.assertEqual(labels, {"panel_id=sample-a;seed=1"})
            requirement = next(
                row
                for row in rows
                if row["row_type"] == "summary_filter_group_report_sum_requirement"
            )
            self.assertEqual(requirement["seed"], "species=arabidopsis")
            self.assertEqual(requirement["metric"], "component_path_boundary_join_patch_paths")
            self.assertEqual(requirement["status"], "ok")
            self.assertEqual(requirement["new"], "1")

    def test_summary_filter_group_required_summary_delta_is_enforced(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "replacement-recommendations.tsv"
            write_summary_tsv(
                base,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.8",
                            "2",
                            "base",
                            "0",
                        )
                        | {"read_terminal_applied_summary_replacement_contains_truth": "2"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "1",
                            "yeast",
                            "mintx",
                            "0.7",
                            "3",
                            "base",
                            "0",
                        )
                        | {"read_terminal_applied_summary_replacement_contains_truth": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.82",
                            "2",
                            "replacement",
                            "0",
                        )
                        | {"read_terminal_applied_summary_replacement_contains_truth": "3"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "1",
                            "yeast",
                            "mintx",
                            "0.71",
                            "3",
                            "replacement",
                            "0",
                        )
                        | {"read_terminal_applied_summary_replacement_contains_truth": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "required_summary_sum_delta": (
                            "read_terminal_applied_summary_replacement_contains_truth>=1"
                        ),
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "true",
                        "required_summary_sum_delta": (
                            "read_terminal_applied_summary_replacement_contains_truth>=1"
                        ),
                    },
                ],
            )

            out = root / "replacement-filtered-delta.tsv"
            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(failed.returncode, 1)

            rows = read_tsv(out)
            audits = {
                row["seed"]: row
                for row in rows
                if row["row_type"] == "summary_filter_group"
            }
            self.assertIn("required_summary_sum_deltas=1", audits["species=arabidopsis"]["note"])
            requirements = {
                row["seed"]: row
                for row in rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            }
            self.assertEqual(requirements["species=arabidopsis"]["status"], "ok")
            self.assertEqual(requirements["species=arabidopsis"]["delta"], "1")
            self.assertIn(
                "summary_filter_group_required_summary_sum_delta",
                requirements["species=arabidopsis"]["note"],
            )
            self.assertEqual(requirements["species=yeast"]["status"], "failed")
            self.assertEqual(requirements["species=yeast"]["delta"], "0")

    def test_candidate_delta_gates_are_group_strict(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            recommendations = root / "partial-recommendations.tsv"
            write_summary_tsv(
                base,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.8",
                            "2",
                            "none",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "3"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "1",
                            "yeast",
                            "mintx",
                            "0.7",
                            "3",
                            "none",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.82",
                            "2",
                            "partial-probe",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "1"}
                    ),
                    (
                        summary_group_panel_row(
                            "sample-b",
                            "1",
                            "yeast",
                            "mintx",
                            "0.71",
                            "3",
                            "partial-probe",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "4"}
                    ),
                ],
            )
            write_summary_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "true",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                ],
            )

            out = root / "partial-filtered-delta.tsv"
            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(recommendations),
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(failed.returncode, 1)

            rows = read_tsv(out)
            requirements = {
                row["seed"]: row
                for row in rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            }
            self.assertEqual(requirements["species=arabidopsis"]["status"], "ok")
            self.assertEqual(requirements["species=arabidopsis"]["delta"], "-2")
            self.assertEqual(requirements["species=yeast"]["status"], "failed")
            self.assertEqual(requirements["species=yeast"]["delta"], "0")

    def test_compare_delta_group_gates_are_enforced_per_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root / "base-panel.tsv"
            new = root / "new-panel.tsv"
            delta_groups = root / "compare-delta-groups.tsv"
            write_summary_tsv(
                base,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.8",
                            "2",
                            "base",
                            "0",
                        )
                        | {"recall_failure_completion_extend_transcripts": "3"}
                        | {"eval_interval_covered_50_recall": "0.7"}
                    ),
                ],
            )
            write_summary_tsv(
                new,
                [
                    (
                        summary_group_panel_row(
                            "sample-a",
                            "1",
                            "arabidopsis",
                            "mintx",
                            "0.82",
                            "2",
                            "guarded",
                            "2",
                        )
                        | {"recall_failure_completion_extend_transcripts": "1"}
                        | {"eval_interval_covered_50_recall": "0.75"}
                    ),
                ],
            )
            write_summary_tsv(
                delta_groups,
                [
                    {
                        "group": "species=arabidopsis",
                        "row_type": "report_sum",
                        "passes_requirement": "true",
                        "required_report_sum": "component_path_exact_delete_pruned_paths>=1",
                    },
                    {
                        "group": "species=arabidopsis",
                        "row_type": "eval_sum_delta",
                        "passes_requirement": "true",
                        "required_eval_sum_delta": (
                            "interval_covered_50_recall>=0;uncontained_contigs<=0"
                        ),
                    },
                    {
                        "group": "species=arabidopsis",
                        "row_type": "summary_sum_delta",
                        "passes_requirement": "true",
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                ],
            )

            out = root / "compare-filtered-delta.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-summary",
                    str(base),
                    "--new-summary",
                    str(new),
                    "--summary-filter",
                    "tool=mintx",
                    "--summary-filter-groups",
                    str(delta_groups),
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--summary-key",
                    "panel_id",
                    "--summary-key",
                    "seed",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            audit = next(row for row in rows if row["row_type"] == "summary_filter_group")
            self.assertEqual(
                audit["summary_filter_group_required_report_sum"],
                "component_path_exact_delete_pruned_paths>=1",
            )
            self.assertEqual(
                audit["summary_filter_group_required_eval_sum_delta"],
                "interval_covered_50_recall>=0;uncontained_contigs<=0",
            )
            self.assertEqual(
                audit["summary_filter_group_candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                audit["summary_filter_group_required_summary_sum_delta"],
                "",
            )
            summary_requirement = next(
                row
                for row in rows
                if row["row_type"] == "aggregate_summary_sum_delta_requirement"
            )
            self.assertEqual(summary_requirement["seed"], "species=arabidopsis")
            self.assertEqual(
                summary_requirement["metric"],
                "recall_failure_completion_extend_transcripts",
            )
            self.assertEqual(summary_requirement["status"], "ok")
            self.assertEqual(summary_requirement["delta"], "-2")
            self.assertEqual(summary_requirement["base_path"], str(delta_groups))
            eval_requirements = {
                row["metric"]: row
                for row in rows
                if row["row_type"] == "summary_filter_group_eval_sum_delta_requirement"
            }
            self.assertEqual(
                set(eval_requirements),
                {"interval_covered_50_recall", "uncontained_contigs"},
            )
            self.assertEqual(
                eval_requirements["interval_covered_50_recall"]["seed"],
                "species=arabidopsis",
            )
            self.assertEqual(
                eval_requirements["interval_covered_50_recall"]["status"], "ok"
            )
            self.assertEqual(
                eval_requirements["interval_covered_50_recall"]["delta"], "0.05"
            )
            self.assertEqual(
                eval_requirements["interval_covered_50_recall"]["base_path"],
                str(delta_groups),
            )
            self.assertEqual(
                eval_requirements["uncontained_contigs"]["seed"],
                "species=arabidopsis",
            )
            self.assertEqual(eval_requirements["uncontained_contigs"]["status"], "ok")
            self.assertEqual(eval_requirements["uncontained_contigs"]["delta"], "0")
            self.assertEqual(
                eval_requirements["uncontained_contigs"]["base_path"],
                str(delta_groups),
            )
            report_requirement = next(
                row
                for row in rows
                if row["row_type"] == "summary_filter_group_report_sum_requirement"
            )
            self.assertEqual(report_requirement["seed"], "species=arabidopsis")
            self.assertEqual(
                report_requirement["metric"],
                "component_path_exact_delete_pruned_paths",
            )
            self.assertEqual(report_requirement["status"], "ok")
            self.assertEqual(report_requirement["new"], "2")
            self.assertEqual(report_requirement["base_path"], str(delta_groups))


class LfTsvOutputTest(unittest.TestCase):
    def assert_lf_tsv(self, data: bytes, column: str, expected: list[str]) -> None:
        stream = io.StringIO(data.decode("utf-8"), newline="")
        header, *rows = csv.reader(stream, delimiter="\t", strict=True)
        self.assertEqual([len(row) for row in rows], [len(header)] * len(expected))
        index = header.index(column)
        self.assertEqual([row[index] for row in rows], expected)

        # Check every byte against standard minimal TSV quoting, including embedded CRLF.
        records = []
        for row in [header, *rows]:
            record = io.StringIO(newline="")
            csv.writer(record, dialect="excel-tab").writerow(row)
            records.append(record.getvalue()[:-2] + "\n")
        self.assertEqual(data, "".join(records).encode("utf-8"))

    def test_stdout_encoding_checked_before_header(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_count_inputs(root)
            for side in ("base", "new"):
                (root / f"{side}.tsv").write_text("id\tcount\n1\t1\n東京\t2\n", encoding="utf-8")

            runs = (*RUN_ARGS, "--seed", "東京")
            metrics = ("--eval-metric", "count", "--report-metric", "count")
            commands = {
                "compare": (SCRIPT.with_name("compare_mintx_runs.py"), *runs, "--phase-key", "count"),
                "runs": (SCRIPT, *runs, *metrics),
                "summaries": (SCRIPT, *SUMMARY_ARGS, "--summary-key", "id", *metrics),
            }
            for mode, command in commands.items():
                for encoding in ("ascii:strict", "latin-1:strict", "cp1252:strict", "ascii:backslashreplace"):
                    with self.subTest(mode=mode, encoding=encoding):
                        result = subprocess.run(
                            [sys.executable, *command], cwd=root, capture_output=True,
                            env={**os.environ, "PYTHONIOENCODING": encoding}, timeout=5,
                        )
                        if encoding == "ascii:backslashreplace":
                            self.assertEqual(result.returncode, 0, result.stderr)
                            self.assertEqual(result.stderr, b"")
                            self.assertIn("東京".encode("ascii", "backslashreplace"), result.stdout)
                        else:
                            self.assertNotEqual(result.returncode, 0)
                            self.assertEqual(result.stdout, b"")
                            self.assertIn(b"stdout", result.stderr)
                            self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)

    def test_lf_reports_round_trip_seeds_and_group_labels(self) -> None:
        labels = ["plain", "a\rb", "a\nb", "a\r\nb", "a\tb", 'a"b']
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                (root / side).mkdir()
                (root / side / "mintx.report.tsv").write_bytes(b"count\t1\n")
            with (root / "input.tsv").open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["compare_variant", "seed", "label", "count"])
                for label in labels:
                    for side in ("base", "new"):
                        writer.writerow([side, "1", label, "1"])

            def run(script: str, *args: str) -> bytes:
                result = subprocess.run(
                    [sys.executable, SCRIPT.with_name(script), *args],
                    cwd=root, capture_output=True, timeout=5,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                return result.stdout

            patterns = ["--base-pattern", "base", "--new-pattern", "new", "--variant", "."]
            for label in labels:
                patterns.extend(["--seed", label])
            with self.subTest(tool="compare"):
                data = run("compare_mintx_runs.py", *patterns, "--counter-key", "count", "--phase-key", "count")
                self.assert_lf_tsv(data, "seed", labels + [""])
            with self.subTest(tool="deltas"):
                data = run(
                    SCRIPT.name, *patterns, "--eval-name", "mintx.report.tsv",
                    "--eval-metric", "count", "--report-metric", "count",
                )
                self.assert_lf_tsv(data, "seed", [label for label in labels for _ in range(2)] + [""] * 4)
            with self.subTest(tool="groups"):
                run(
                    "summarize_compare_variant_delta_groups.py", "--summary", "input.tsv",
                    "--baseline-variant", "base", "--candidate-variant", "new",
                    "--pair-key", "seed", "--group-by", "label",
                    "--require-report-sum", "count>=1", "--out", "groups.tsv",
                )
                data = (root / "groups.tsv").read_bytes()
                self.assert_lf_tsv(data, "group", [f"label={label}" for label in sorted(labels)])


class SingleReportOutputTest(unittest.TestCase):
    """Exercise the shared --out behavior through each CLI, including both delta modes."""

    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for side, count in (("base", 2), ("new", 1)):
            (self.root / side).mkdir()
            (self.root / side / "mintx.report.tsv").write_text(f"count\t{count}\n")
            (self.root / f"{side}.tsv").write_text(f"seed\treport_count\n1\t{count}\n")

        summaries = ("--base-summary", "base.tsv", "--new-summary", "new.tsv")
        gate = ("--require-new-report", "count=2")
        self.commands = {
            "compare": (
                SCRIPT.with_name("compare_mintx_runs.py"), *RUN_ARGS,
                "--phase-key", "count", "--counter-key", "count", "--fail-on-mismatch",
            ),
            "runs": (SCRIPT, *RUN_ARGS, *gate),
            "summaries": (SCRIPT, *summaries, *gate),
            "groups": (
                SCRIPT.with_name("summarize_mintx_report_sum_groups.py"), "--summary", "new.tsv",
                "--require-sum", "count>=2", "--require-passing-group",
            ),
        }

    def invoke(self, name: str, *args: str) -> subprocess.CompletedProcess[bytes]:
        return subprocess.run(
            [sys.executable, *self.commands[name], *args], cwd=self.root, capture_output=True, timeout=5,
        )

    def test_invalid_destinations(self) -> None:
        os.mkfifo(self.root / "pipe")
        (self.root / "pipe-link").symlink_to("pipe")
        (self.root / "loop").symlink_to("loop")
        # resolve() normalizes this link, but open() must traverse the missing directory.
        (self.root / "broken").symlink_to("missing/../target")
        (self.root / "file").write_bytes(b"keep")
        nonregular = ("pipe", "pipe-link", "missing/../pipe", "base")
        for name in self.commands:
            for out in (*nonregular, "loop", "broken", "file/report.tsv"):
                with self.subTest(name=name, out=out):
                    result = self.invoke(name, "--out", out)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, b"")
                    self.assertIn(f"--out {out}".encode(), result.stderr)
                    self.assertNotIn(b"Traceback", result.stderr)
                    if out in nonregular:
                        self.assertIn(b"not a regular file", result.stderr)
                    self.assertFalse((self.root / "missing").exists())
        self.assertEqual((self.root / "file").read_bytes(), b"keep")

    def assert_gate_report(self, name: str, path: Path) -> None:
        result = self.invoke(name, "--out", str(path))
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(result.stderr, b"")
        self.assertEqual(result.stdout, f"{path}\n".encode())

    def test_preserves_destination_changes_after_first_input_read(self) -> None:
        for tool, reader, args, first in (
            (compare, "read_report", RUN_ARGS, "base/mintx.report.tsv"),
            (deltas, "read_metric_tsv", RUN_ARGS, "base/mintx.eval.tsv"),
            (deltas, "read_wide_tsv", SUMMARY_ARGS, "base.tsv"),
        ):
            read = getattr(tool, reader)
            for change in ("symlink", "hardlink", "edit", "delete", "create"):
                with self.subTest(reader=reader, change=change):
                    root = self.root / f"{reader}-{change}"
                    root.mkdir()
                    write_count_inputs(root)
                    source = root / first
                    original = source.read_bytes()
                    out = root / "report.tsv"
                    if change != "create":
                        out.write_bytes(b"before")
                        os.utime(out, (1, 1))

                    def read_then_change(path):
                        result = read(path)
                        if path == source:
                            if change in ("symlink", "hardlink", "delete"):
                                out.unlink()
                            if change == "symlink":
                                out.symlink_to(source)
                            elif change == "hardlink":
                                os.link(source, out)
                            elif change in ("edit", "create"):
                                out.write_bytes(b"edited")
                        return result

                    paths = {side: str(root / side) for side in ("base", "new", "base.tsv", "new.tsv")}
                    argv = [tool.__name__, *(paths.get(arg, arg) for arg in args), "--out", str(out)]
                    stdout, stderr = io.StringIO(), io.StringIO()
                    with mock.patch.object(tool, reader, read_then_change), mock.patch.multiple(
                        sys, argv=argv, stdout=stdout, stderr=stderr
                    ):
                        with self.assertRaises(SystemExit) as error:
                            tool.main()
                    self.assertEqual(stdout.getvalue(), "")
                    self.assertIn(f"--out {out}", str(error.exception))
                    self.assertNotIn("Traceback", stderr.getvalue())
                    self.assertEqual(source.read_bytes(), original)
                    if change in ("symlink", "hardlink"):
                        self.assertTrue(out.samefile(source))
                        self.assertEqual(out.is_symlink(), change == "symlink")
                    elif change == "delete":
                        self.assertFalse(os.path.lexists(out))
                    else:
                        self.assertEqual(out.read_bytes(), b"edited")

    def test_missing_run_inputs_through_a_symlinked_parent(self) -> None:
        (self.root / "link").symlink_to("base", target_is_directory=True)
        existing = self.root / "base" / "copy"
        existing.write_bytes(b"keep")
        # Determine name equivalence on the test volume outside the run directories.
        (self.root / "Data").touch()
        (self.root / "café").touch()
        cases = (
            ("Data", "Data/../../copy", True),
            ("Data/raw", "Data", True),
            ("Data", "data", (self.root / "data").exists()),
            ("café", "cafe\u0301", (self.root / "cafe\u0301").exists()),
            ("Data", "Data2", False),
            ("Data/raw", "Data/report", False),
        )
        for name, option in (("compare", "--principal-file"), ("runs", "--eval-name")):
            for i, (source, dest, conflict) in enumerate(cases):
                with self.subTest(name=name, dest=dest):
                    folder = f"{name}-{i}"
                    out = f"link/{folder}/{dest}"
                    result = self.invoke(name, option, f"{folder}/{source}", "--out", out)
                    if conflict:
                        self.assertNotEqual(result.returncode, 0)
                        self.assertEqual(result.stdout, b"")
                        self.assertIn(f"--out {out}".encode(), result.stderr)
                        self.assertIn(f"input file base/{folder}/{source}".encode(), result.stderr)
                        self.assertNotIn(b"Traceback", result.stderr)
                        self.assertFalse((self.root / "base" / folder).exists())
                    else:
                        self.assertEqual(result.returncode, 1, result.stderr)  # Failed gate still writes.
                        self.assertEqual(result.stderr, b"")
                        self.assertEqual(result.stdout, f"{out}\n".encode(), result.stderr)
                        self.assertTrue((self.root / out).is_file())
        self.assertEqual(existing.read_bytes(), b"keep")

    def test_run_input_hard_links_through_a_missing_directory(self) -> None:
        for name, option in (("compare", "--principal-file"), ("runs", "--eval-name")):
            for i, dest in enumerate(("alias", "nested/alias", "missing/../nested/alias")):
                with self.subTest(name=name, dest=dest):
                    folder = f"{name}-{i}"
                    run = self.root / "base" / folder
                    (run / "nested").mkdir(parents=True)
                    data = run / "Data"
                    data.write_bytes(b"count\t2\n")
                    alias = (run / dest).resolve()
                    os.link(data, alias)

                    source = f"{folder}/missing/../Data"
                    out = f"base/{folder}/{dest}"
                    result = self.invoke(name, option, source, "--out", out)
                    self.assertEqual(result.returncode, 2 if name == "compare" else 1, result.stderr)
                    self.assertEqual(result.stdout, b"")
                    self.assertIn(f"--out {out} conflicts with input file base/{source}".encode(), result.stderr)
                    self.assertNotIn(b"Traceback", result.stderr)
                    self.assertFalse((run / "missing").exists())
                    self.assertEqual(data.read_bytes(), b"count\t2\n")
                    self.assertTrue(alias.samefile(data))

    def test_failed_gates_write_nested_files_and_follow_output_links(self) -> None:
        for name in self.commands:
            with self.subTest(name=name):
                out = self.root / name / "nested" / "report.tsv"
                self.assert_gate_report(name, out)
                expected = out.read_bytes()
                self.assertTrue(expected.endswith(b"\r\n"))
                link = self.root / f"{name}.tsv"
                link.symlink_to(out)
                out.write_bytes(b"replace")
                self.assert_gate_report(name, link)
                self.assertTrue(link.is_symlink())
                self.assertEqual(out.read_bytes(), expected)
                if name != "groups":
                    stdout = self.invoke(name)
                    self.assertEqual(stdout.returncode, 1, stdout.stderr)
                    self.assertEqual(stdout.stdout, expected.replace(b"\r\n", b"\n"))


def write_count_inputs(root: Path) -> None:
    for side, count in (("base", "1"), ("new", "3")):
        (root / side).mkdir()
        for name in ("mintx.eval.tsv", "mintx.report.tsv"):
            (root / side / name).write_text(f"count\t{count}\n")
        (root / f"{side}.tsv").write_text(f"id\tside\tcount\na\t{side}\t{count}\n")


def write_run(
    run_dir: Path,
    *,
    recall: str,
    uncontained: str,
    preset: str,
    pruned: str = "0",
    interval_50: str = "",
    interval_75: str = "",
    partial: str = "",
) -> None:
    run_dir.mkdir(parents=True)
    eval_rows = [
        {"metric": "full_transcript_recall", "value": recall},
        {"metric": "uncontained_contigs", "value": uncontained},
    ]
    if interval_50:
        eval_rows.append({"metric": "interval_covered_50_recall", "value": interval_50})
    if interval_75:
        eval_rows.append({"metric": "interval_covered_75_recall", "value": interval_75})
    if partial:
        eval_rows.append({"metric": "partial_interval_transcripts", "value": partial})
    write_metric_tsv(run_dir / "mintx.eval.tsv", eval_rows)
    write_metric_tsv(
        run_dir / "mintx.report.tsv",
        [
            {"metric": "component_prune_exact_delete_preset", "value": preset},
            {"metric": "component_path_exact_delete_pruned_paths", "value": pruned},
        ],
    )


def write_metric_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["metric", "value"])
        writer.writeheader()
        writer.writerows(rows)


def write_summary_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def summary_panel_row(
    panel_id: str,
    seed: str,
    tool: str,
    recall: str,
    uncontained: str,
    preset: str,
) -> dict[str, str]:
    return {
        "panel_id": panel_id,
        "seed": seed,
        "tool": tool,
        "eval_full_transcript_recall": recall,
        "eval_uncontained_contigs": uncontained,
        "report_component_prune_exact_delete_preset": preset,
    }


def full_recovery_row(
    panel_id: str,
    seed: str,
    tool: str,
    full_interval_or_contained: str,
    mean_coverage: str,
    full_kmer_recall: str,
    mean_kmer_coverage: str,
) -> dict[str, str]:
    return {
        "panel_id": panel_id,
        "seed": seed,
        "tool": tool,
        "eval_full_interval_or_truth_contained_recall": full_interval_or_contained,
        "eval_mean_transcript_coverage": mean_coverage,
        "eval_full_transcript_kmer_recall": full_kmer_recall,
        "eval_mean_transcript_kmer_coverage": mean_kmer_coverage,
    }


def summary_backlog_row(
    panel_id: str,
    seed: str,
    tool: str,
    terminal_extend: str,
    stitch_bridge: str,
) -> dict[str, str]:
    return {
        "panel_id": panel_id,
        "seed": seed,
        "tool": tool,
        "status": "ok",
        "recall_failure_completion_extend_transcripts": terminal_extend,
        "recall_failure_completion_stitch_bridge_transcripts": stitch_bridge,
    }


def summary_group_panel_row(
    panel_id: str,
    seed: str,
    species: str,
    tool: str,
    recall: str,
    uncontained: str,
    preset: str,
    pruned: str,
) -> dict[str, str]:
    row = summary_panel_row(panel_id, seed, tool, recall, uncontained, preset)
    row["species"] = species
    row["report_component_path_exact_delete_pruned_paths"] = pruned
    return row


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
