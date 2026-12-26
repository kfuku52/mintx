#!/usr/bin/env python3
"""Tests for summarize_tool_leaderboard.py."""

from __future__ import annotations

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_tool_leaderboard.py")


class SummarizeToolLeaderboardTest(unittest.TestCase):
    def run_cli(
        self, *args: str | bytes | Path, expect_error: bool = False, module: bool = False
    ) -> subprocess.CompletedProcess[str]:
        target = ["-m", "bench.summarize_tool_leaderboard"] if module else [str(SCRIPT)]
        result = subprocess.run(
            [sys.executable, *target, *args],
            cwd=SCRIPT.parent.parent,
            capture_output=True,
            text=True,
            timeout=5,
        )
        if expect_error:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertEqual(result.stdout, "")
            self.assertNotIn("Traceback", result.stderr)
        else:
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr, "")
        return result

    def test_rejects_output_over_any_summary_or_alias(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, last = root / "first.tsv", root / "last.tsv"
            write_tsv(first, [aggregate_row("mintx", "0.30", "1")])
            write_tsv(last, [aggregate_row("trinity", "0.25", "7")])
            originals = {path: path.read_bytes() for path in (first, last)}
            symlink, hardlink = root / "sym.tsv", root / "hard.tsv"
            symlink.symlink_to(last)
            hardlink.hardlink_to(first)

            for out, source in ((first, first), (last, last), (symlink, last), (hardlink, first)):
                with self.subTest(out=out):
                    result = self.run_cli(
                        "--summary", first, "--summary", last, "--out", out, expect_error=True
                    )
                    self.assertIn(f"--out {out} conflicts with input file {source}", result.stderr)
                    for path, original in originals.items():
                        self.assertEqual(path.read_bytes(), original)

    def test_rejects_special_outputs_and_reports_path_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            write_tsv(summary, [aggregate_row("mintx", "0.30", "1")])
            original = summary.read_bytes()
            fifo, link, loop = root / "fifo", root / "link", root / "loop"
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            loop.symlink_to(loop)

            hidden = root / "new" / ".." / "fifo"
            for out in (root, fifo, link, hidden, loop, summary / "out.tsv"):
                with self.subTest(out=out):
                    result = self.run_cli("--summary", summary, "--out", out, expect_error=True)
                    self.assertIn(f"--out {out}", result.stderr)
                    if out in (root, fifo, link, hidden):
                        self.assertIn("regular file", result.stderr)
                    self.assertFalse((root / "new").exists())
                    self.assertEqual(summary.read_bytes(), original)

    def test_unreadable_summary_preserves_existing_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "leaderboard.tsv"
            out.write_bytes(b"previous results\n")
            invalid = root / "invalid.tsv"
            invalid.write_bytes(b"tool\n\xff\n")
            oversized = root / "large.tsv"
            oversized.write_bytes(b"tool\ndemo\n" + b"x" * (csv.field_size_limit() + 1))
            fifo, link = root / "fifo", root / "link"
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            for path in (root / "missing.tsv", root, invalid, oversized, fifo, link):
                with self.subTest(path=path):
                    result = self.run_cli("--summary", path, "--out", out, expect_error=True)
                    self.assertIn(f"--summary {path}", result.stderr)
                    if path in (root, fifo, link):
                        self.assertIn("regular file", result.stderr)
                    self.assertEqual(out.read_bytes(), b"previous results\n")

    def test_malformed_later_summary_preserves_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, bad, out = root / "first.tsv", root / "bad.tsv", root / "leaderboard.tsv"
            header = "tool\tstatus\tdataset\tvariant\tseconds"
            first.write_text(f"{header}\nbase\tok\td\t\t3\n")
            out.write_bytes(b"previous results\n")
            for content, reason in (
                ("", "missing TSV header"),
                ("name\tstatus\nfast\tok\n", "missing required header 'tool'"),
                (f"{header}\t \n", "blank header"),
                (f"{header}\t_summary_path\n", "reserved header '_summary_path'"),
                (
                    f"{header}\tseconds\nfast\tok\td\tv\t1\t9\nslow\tok\td\tv\t2\t1\n",
                    "duplicate header 'seconds'",
                ),
                (f"{header}\nfast\tok\td\tv\n", "expected 5 columns, got 4"),
                (f"{header}\nfast\tok\td\tv\t1\t\n", "expected 5 columns, got 6"),
                (f'{header}\nfast\tok\td\t"v"x\t1\n', "invalid TSV"),
                (f'{header}\nfast\tok\td\t"v\t1\n', "invalid TSV"),
            ):
                with self.subTest(content=content):
                    bad.write_text(content)
                    result = self.run_cli(
                        "--summary", first, "--summary", bad, "--out", out, expect_error=True
                    )
                    self.assertIn(f"--summary {bad}", result.stderr)
                    self.assertIn(reason, result.stderr)
                    self.assertEqual(out.read_bytes(), b"previous results\n")

    def test_rejects_blank_tools_in_later_summary_before_writing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, last = root / "first.tsv", root / "last.tsv"
            first.write_text("tool\tstatus\tseconds\nbase\tok\t3\n")
            existing, new = root / "old.tsv", root / "new" / "leaderboard.tsv"
            existing.write_bytes(b"previous results\n")
            prefix = 'tool\tstatus\ttool_label\tseconds\n"two\nlines"\tok\t\t2\n\n'
            for content, ordinal in (
                ('tool\n\n""\n', 1),
                (prefix + "\tok\t\t1\n", 2),
                (prefix + "   \tok\t\t1\n", 2),
                (prefix + '"\t\u3000\n"\tfailed\talias\t1\n', 2),
            ):
                last.write_text(content, encoding="utf-8")
                for out in (existing, new):
                    with self.subTest(content=content, out=out):
                        result = self.run_cli(
                            "--summary", first, "--summary", last, "--out", out, expect_error=True
                        )
                        self.assertIn(f"--summary {last}", result.stderr)
                        self.assertIn(f"data row {ordinal}", result.stderr)
                        self.assertIn("tool", result.stderr)
                        self.assertEqual(existing.read_bytes(), b"previous results\n")
                        self.assertFalse(new.parent.exists())

    def test_nonblank_tools_keep_exact_spelling_and_ranks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            empty, summary, out = root / "empty.tsv", root / "summary.tsv", root / "out.tsv"
            empty.write_text("tool\n")
            summary.write_text(
                '\ufefftool\tstatus\tseconds\n\n" a\tb\r\nc "\tok\t1\n\n"a\tb\r\nc"\tavailable\t2\n',
                encoding="utf-8",
            )
            self.run_cli("--summary", empty, "--summary", summary, "--out", out)
            rows = read_tsv(out)
            self.assertEqual([row["tool"] for row in rows], [" a\tb\r\nc ", "a\tb\r\nc"])
            self.assertEqual([row["mean_seconds_rank"] for row in rows], ["1", "2"])

    def test_rejects_missing_requested_columns_before_creating_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "first.tsv", root / "second.tsv"
            first.write_text("tool\tstatus\tdataset\tvariant\nfast\tok\td\tv\n")
            second.write_text("tool\tstatus\tdataset\n")
            out = root / "new" / "leaderboard.tsv"
            args = ["--summary", first, "--summary", second, "--out", out]
            for flag, valid, missing in (
                ("--group-column", "dataset", "variant"),
                ("--label-column", "variant", "varaint"),
            ):
                with self.subTest(flag=flag):
                    result = self.run_cli(*args, flag, valid, flag, missing, expect_error=True)
                    self.assertIn(flag, result.stderr)
                    self.assertIn(missing, result.stderr)
                    self.assertIn("--summary", result.stderr)
                    if flag == "--group-column":
                        self.assertIn(str(second), result.stderr)
                    self.assertFalse(out.parent.exists())

    def test_bom_and_quoted_cells_preserve_labels_and_ranks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "leaderboard.tsv"
            summary.write_text(
                '\ufeff"tool"\tstatus\tdataset\tvariant\tseconds\r\n'
                'slow\tok\t"d\t1"\t\t2\r\n'
                'fast\tok\t"d\t1"\t"v""1\r\nnext"\t"1"\r\n',
                encoding="utf-8",
            )
            self.run_cli(
                "--summary", summary, "--group-column", "dataset",
                "--label-column", "variant", "--out", out, module=True,
            )
            fast, slow = read_tsv(out)
            self.assertEqual((fast["tool_label"], slow["tool_label"]), ('fast:v"1\r\nnext', "slow"))
            self.assertEqual((fast["mean_seconds_rank"], slow["mean_seconds_rank"]), ("1", "2"))
            self.assertEqual((fast["speed_win_groups"], slow["speed_win_groups"]), ("1", "0"))

    def test_label_columns_can_appear_in_only_some_headers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, empty = root / "first.tsv", root / "second.tsv", root / "empty.tsv"
            first.write_text("tool\tstatus\tdataset\tseconds\nbase\tok\td\t3\n")
            second.write_text(
                "tool\tstatus\tdataset\tseconds\tvariant\nother\tok\td\t2\t\nbase\tok\td\t1\tv\n"
            )
            empty.write_text("tool\tbatch\n")
            out = root / "leaderboard.tsv"
            self.run_cli(
                "--summary", first, "--summary", second, "--summary", empty,
                "--label-column", "variant", "--label-column", "batch", "--out", out,
            )
            labels = [row["tool_label"] for row in read_tsv(out)]
            self.assertEqual(labels, ["base:v", "other", "base"])

    def test_rejects_ambiguous_label_parts_before_averaging(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "leaderboard.tsv"
            out.write_bytes(b"previous results\n")
            for first, second, label in (
                (("base", "test", "level:2"), ("base", "test:level", "2"), "base:test:level:2"),
                (("base", "test", ""), ("base", "", "test"), "base:test"),
                (("base", "test", ""), ("base:test", "", ""), "base:test"),
            ):
                with self.subTest(first=first, second=second):
                    rows = [
                        {"tool": tool, "a": a, "b": b, "status": "ok", "seconds": seconds}
                        for (tool, a, b), seconds in ((first, "1"), (second, "9"))
                    ]
                    write_tsv(summary, rows)
                    result = self.run_cli(
                        "--summary", summary, "--label-column", "a", "--label-column", "b",
                        "--out", out, expect_error=True,
                    )
                    self.assertIn(f"ambiguous tool label {label!r}", result.stderr)
                    self.assertIn(f"--summary {summary}", result.stderr)
                    for tool, a, b in (first, second):
                        self.assertIn(f"tool={tool!r}, a={a!r}, b={b!r}", result.stderr)
                    self.assertEqual(out.read_bytes(), b"previous results\n")

    def test_rejects_label_collisions_across_groups_and_summaries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "first.tsv", root / "second.tsv"
            out = root / "new" / "leaderboard.tsv"
            first.write_text("tool\ttool_label\tdataset\tstatus\ta\nbase\tshared\td1\tok\ttest\n")
            for tool, args, label in (
                ("base", ["--label-column", "a", "--label-column", "b"], "base:test"),
                ("other", [], "shared"),
            ):
                with self.subTest(tool=tool):
                    second.write_text(
                        f"tool\ttool_label\tdataset\tstatus\tb\n{tool}\tshared\td2\tok\ttest\n"
                    )
                    result = self.run_cli(
                        "--summary", first, "--summary", second, "--out", out,
                        "--group-column", "dataset", *args, expect_error=True, module=True,
                    )
                    self.assertIn(f"ambiguous tool label {label!r}", result.stderr)
                    for source in (first, second):
                        self.assertIn(f"--summary {source}", result.stderr)
                    self.assertFalse(out.parent.exists())

    def test_equivalent_label_values_preserve_repeats_and_label_precedence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, out = root / "first.tsv", root / "second.tsv", root / "leaderboard.tsv"
            first.write_text(
                "tool\ttool_label\tdataset\tstatus\ta\tseconds\nbase\tone\td\tok\tx:y\t1\n"
            )
            second.write_text(
                "tool\ttool_label\tdataset\tstatus\ta\tb\tseconds\n"
                "base\tone\td\tok\tx:y\t\t3\n"
                "base\ttwo\td\tok\tx:y\tdefault\t5\n"
                "base\ttwo\td\tok\tx:y\t.\t7\n"
            )
            args = ["--summary", first, "--summary", second, "--out", out]
            self.run_cli(*args)
            self.assertEqual(
                [(r["tool_label"], r["mean_seconds"]) for r in read_tsv(out)],
                [("one", "2"), ("two", "6")],
            )
            self.run_cli(*args, "--label-column", "a", "--label-column", "b")
            (item,) = read_tsv(out)
            self.assertEqual((item["tool_label"], item["mean_seconds"]), ("base:x:y", "4"))
            self.assertEqual(item["source_paths"], f"{first},{second}")

    def test_unencodable_metric_preserves_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "summary.tsv", root / "leaderboard.tsv"
            summary.write_bytes(b"tool\ndemo\n")
            out.write_bytes(b"previous results\n")
            result = self.run_cli(
                "--summary", summary, "--metric", b"bad\xff", "--out", out, expect_error=True
            )
            self.assertEqual(result.returncode, 1)
            self.assertIn(f"--out {out}", result.stderr)
            self.assertEqual(out.read_bytes(), b"previous results\n")

    def test_rejects_group_keys_and_fixed_column_collisions_for_both_metric_options(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "summary.tsv", root / "leaderboard.tsv"
            write_tsv(
                summary,
                [
                    {"tool": "fast", "status": "ok", "seconds": "1", "seconds_rank": "8"},
                    {"tool": "slow", "status": "ok", "seconds": "2", "seconds_rank": "1"},
                ],
            )
            conflicts = {
                "tool": "group key",
                "status": "group key",
                "tool_label": "group key",
                "_source_paths": "group key",
                "_identity_key": "group key",
                "seconds_rank": "mean_seconds_rank",
                "quality_rank": "mean_quality_rank",
                "peak_rss_bytes_rank": "mean_peak_rss_bytes_rank",
            }
            for option in ("--metric", "--quality-metric"):
                for metric, conflict in conflicts.items():
                    with self.subTest(option=option, metric=metric):
                        out.write_bytes(b"previous results\n")
                        result = self.run_cli(
                            "--summary", summary, "--out", out, option, metric, expect_error=True
                        )
                        self.assertIn(option, result.stderr)
                        self.assertIn(repr(metric), result.stderr)
                        self.assertIn(conflict, result.stderr)
                        self.assertEqual(out.read_bytes(), b"previous results\n")

    def test_rejects_overlapping_columns_for_default_and_requested_metrics_in_either_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "summary.tsv", root / "new" / "leaderboard.tsv"
            write_tsv(summary, [aggregate_row("mintx", "0.30", "1")])
            for metric, args in (
                ("seconds", ["--metric", "rank_seconds"]),
                ("seconds", ["--quality-metric", "rank_seconds"]),
                ("remap_overall_alignment_rate", ["--metric", "rank_remap_overall_alignment_rate"]),
                ("score", ["--metric", "score", "--metric", "rank_score"]),
                ("score", ["--metric", "rank_score", "--metric", "score"]),
                ("score", ["--quality-metric", "score", "--metric", "rank_score"]),
                ("score", ["--quality-metric", "rank_score", "--metric", "score"]),
            ):
                with self.subTest(args=args):
                    result = self.run_cli("--summary", summary, "--out", out, *args, expect_error=True)
                    self.assertIn(repr(metric), result.stderr)
                    self.assertIn(repr(f"rank_{metric}"), result.stderr)
                    self.assertIn(f"mean_rank_{metric}", result.stderr)
                    self.assertFalse(out.parent.exists())

    def test_repeated_metrics_keep_distinct_columns_and_ranking(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "summary.tsv", root / "leaderboard.tsv"
            write_tsv(
                summary,
                [
                    {"tool": "slow", "status": "ok", "seconds": "2", "score": "7", "rank_other": "9"},
                    {"tool": "fast", "status": "ok", "seconds": "1", "score": "7", "rank_other": "4"},
                ],
            )
            args = [
                "--summary", summary, "--out", out,
                "--quality-metric", "score", "--metric", "rank_other",
            ]
            self.run_cli(*args)
            baseline = out.read_bytes()
            self.run_cli(*args, "--metric", "rank_other", "--metric", "seconds", "--metric", "score")
            self.assertEqual(out.read_bytes(), baseline)
            with out.open(newline="") as handle:
                header = next(csv.reader(handle, delimiter="\t"))
            self.assertEqual(len(header), len(set(header)))
            self.assertEqual(
                header[-5:],
                [
                    "mean_rank_other",
                    "min_rank_other",
                    "max_rank_other",
                    "mean_rank_rank_other",
                    "win_groups_rank_other",
                ],
            )
            fast, slow = read_tsv(out)
            self.assertEqual((fast["tool"], slow["tool"]), ("fast", "slow"))
            self.assertEqual((fast["mean_seconds_rank"], slow["mean_seconds_rank"]), ("1", "2"))
            self.assertEqual((fast["mean_rank_other"], slow["mean_rank_other"]), ("4", "9"))
            self.assertEqual((fast["mean_rank_rank_other"], slow["mean_rank_rank_other"]), ("2", "1"))

    def test_allows_distinct_input_and_output_namespaces_when_seconds_is_absent(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "summary.tsv", root / "leaderboard.tsv"
            write_tsv(
                summary,
                [{"tool": "mintx", "status": "ok", "rank_seconds": "4", "mean_rank_seconds": "9"}],
            )
            self.run_cli(
                "--summary", summary, "--out", out,
                "--quality-metric", "rank_seconds", "--metric", "mean_rank_seconds",
            )
            (item,) = read_tsv(out)
            self.assertEqual(item["mean_rank_seconds"], "4")
            self.assertEqual(item["mean_mean_rank_seconds"], "9")

    def test_writes_through_symlink_to_unrelated_regular_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            write_tsv(summary, [aggregate_row("mintx", "0.30", "1")])
            original = summary.read_bytes()
            target = root / "existing.tsv"
            target.write_bytes(b"previous results\n")
            out = root / "leaderboard.tsv"
            out.symlink_to(target)

            self.run_cli("--summary", summary, "--out", out)
            self.assertTrue(out.is_symlink())
            self.assertEqual(read_tsv(target)[0]["source_paths"], str(summary))
            self.assertEqual(summary.read_bytes(), original)

    def test_repeated_summaries_and_aliases_do_not_change_ranks_or_provenance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "first.tsv", root / "second.tsv"
            write_tsv(first, [row("d", "mintx", "0.8", "1", "100", "500")])
            write_tsv(
                second,
                [
                    row("d", "mintx", "0.8", "7", "100", "500"),
                    row("d", "trinity", "0.8", "3", "100", "500"),
                ],
            )
            symlink, hardlink = root / "z-alias.tsv", root / "hard.tsv"
            symlink.symlink_to(first)
            hardlink.hardlink_to(first)
            out = root / "nested" / "leaderboard.tsv"
            args = ["--summary", symlink, "--summary", second, "--out", out]
            result = self.run_cli(*args, module=True)
            self.assertEqual(result.stdout, f"{out}\n")
            baseline = out.read_bytes()
            rows = {item["tool"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx"]["mean_seconds"], "4")
            self.assertEqual(rows["mintx"]["mean_seconds_rank"], "2")
            self.assertEqual(rows["mintx"]["source_paths"], f"{second},{symlink}")

            for repeats in (["--summary", symlink], ["--summary", first, "--summary", hardlink]):
                with self.subTest(repeats=repeats):
                    out.write_bytes(b"replace me\n")
                    self.run_cli(*args, *repeats)
                    self.assertEqual(out.read_bytes(), baseline)

    def test_keeps_distinct_identical_files_and_repeated_observations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, copy = root / "first.tsv", root / "second.tsv"
            write_tsv(first, [aggregate_row("mintx", "0.30", seconds) for seconds in ("1", "1", "7")])
            copy.write_bytes(first.read_bytes())
            out = root / "leaderboard.tsv"
            self.run_cli("--summary", first, "--summary", copy, "--summary", first, "--out", out)

            (item,) = read_tsv(out)
            self.assertEqual(item["groups"], "2")
            self.assertEqual(item["mean_seconds"], "3")
            self.assertEqual(item["source_paths"], f"{first},{copy}")

    def test_ranks_tools_across_matched_summary_groups(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    row("seed1", "mintx", "0.90", "1.0", "100", "500"),
                    row("seed1", "rnaspades", "0.80", "2.0", "300", "300"),
                    row("seed1", "rnabloom", "0.85", "3.0", "900", "400"),
                    row("seed2", "mintx", "0.70", "1.5", "120", "550"),
                    row("seed2", "rnaspades", "0.75", "2.5", "320", "320"),
                    row("seed2", "rnabloom", "0.85", "3.5", "950", "420"),
                ],
            )
            out = root / "leaderboard.tsv"
            self.run_cli("--summary", summary, "--out", out)

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx"]["quality_metric"], "eval_path_full_recall")
            self.assertEqual(rows["mintx"]["groups"], "2")
            self.assertEqual(rows["mintx"]["quality_win_groups"], "1")
            self.assertEqual(rows["rnabloom"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx"]["speed_win_groups"], "2")
            self.assertEqual(rows["mintx"]["rss_win_groups"], "2")
            self.assertEqual(rows["rnaspades"]["compact_win_groups"], "2")
            self.assertEqual(rows["mintx"]["mean_quality_rank"], "2")
            self.assertEqual(rows["rnabloom"]["mean_quality_rank"], "1.5")

    def test_explicit_status_overrides_aggregates_before_ranking_groups(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "leaderboard.tsv"
            counts = {"failed_runs": "0", "missing_runs": "0"}
            write_tsv(
                summary,
                [
                    dict(tool="mixed", status="ok", score="10", seconds="1"),
                    dict(tool="mixed", status="failed", statuses="ok", score="10", seconds="1"),
                    dict(tool="absent", status="missing", score="9", seconds="2", **counts),
                    dict(tool="winner", status="available", statuses="failed", score="8", seconds="3"),
                    dict(tool="aggregate", status="", statuses="ok:3", score="7", seconds="4", **counts),
                    dict(tool="other", status="ok", score="6", seconds="5"),
                ],
            )
            self.run_cli("--summary", summary, "--out", out, "--quality-metric", "score")
            rows = read_tsv(out)
            self.assertEqual(
                [
                    (r["tool"], r["failed_groups"], r["mean_quality_rank"], r["mean_seconds_rank"])
                    for r in rows
                ],
                [
                    ("winner", "0", "1", "1"),
                    ("aggregate", "0", "2", "2"),
                    ("other", "0", "3", "3"),
                    ("absent", "1", "", ""),
                    ("mixed", "1", "", ""),
                ],
            )
            self.assertEqual((rows[0]["quality_win_groups"], rows[0]["speed_win_groups"]), ("1", "1"))

    def test_label_column_separates_compare_variants(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    variant_row("high", "0.90", "2.0"),
                    variant_row("low", "0.88", "1.5"),
                    {
                        "dataset": "d1",
                        "seed": "7",
                        "tool": "rnaspades",
                        "compare_variant": "",
                        "status": "ok",
                        "seconds": "3.0",
                        "peak_rss_bytes": "400",
                        "eval_path_full_recall": "0.50",
                    },
                ],
            )
            out = root / "leaderboard.tsv"
            self.run_cli("--summary", summary, "--out", out, "--label-column", "compare_variant")

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertIn("mintx_multimin:high", rows)
            self.assertIn("mintx_multimin:low", rows)
            self.assertEqual(rows["mintx_multimin:high"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx_multimin:low"]["speed_win_groups"], "1")

    def test_auto_quality_falls_back_to_remap_for_truth_free_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.aggregate.tsv"
            write_tsv(
                summary,
                [
                    aggregate_row("mintx_adaptive", "0.30", "1.0"),
                    aggregate_row("rnaspades", "0.25", "2.0"),
                ],
            )
            out = root / "leaderboard.tsv"
            self.run_cli("--summary", summary, "--out", out)

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx_adaptive"]["quality_metric"], "remap_overall_alignment_rate")
            self.assertEqual(rows["mintx_adaptive"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx_adaptive"]["speed_win_groups"], "1")

    def test_default_metrics_include_partial_interval_and_coverage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            mintx = row("seed1", "mintx", "0.40", "1.0", "100", "500")
            rnaspades = row("seed1", "rnaspades", "0.50", "2.0", "300", "600")
            mintx.update(
                {
                    "eval_full_interval_or_truth_contained_recall": "0.40",
                    "eval_interval_covered_recall": "0.90",
                    "eval_interval_covered_75_recall": "0.70",
                    "eval_mean_transcript_coverage": "0.80",
                    "eval_full_transcript_kmer_recall": "0.60",
                    "eval_mean_transcript_kmer_coverage": "0.85",
                }
            )
            rnaspades.update(
                {
                    "eval_full_interval_or_truth_contained_recall": "0.50",
                    "eval_interval_covered_recall": "0.80",
                    "eval_interval_covered_75_recall": "0.60",
                    "eval_mean_transcript_coverage": "0.70",
                    "eval_full_transcript_kmer_recall": "0.90",
                    "eval_mean_transcript_kmer_coverage": "0.95",
                }
            )
            write_tsv(summary, [mintx, rnaspades])
            out = root / "leaderboard.tsv"
            self.run_cli("--summary", summary, "--out", out)

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx"]["mean_eval_interval_covered_recall"], "0.9")
            self.assertEqual(rows["mintx"]["win_groups_eval_interval_covered_75_recall"], "1")
            self.assertEqual(rows["mintx"]["mean_rank_eval_mean_transcript_coverage"], "1")
            self.assertEqual(rows["rnaspades"]["mean_rank_eval_full_transcript_kmer_recall"], "1")
            self.assertEqual(rows["rnaspades"]["win_groups_eval_mean_transcript_kmer_coverage"], "1")
            self.assertEqual(
                rows["mintx"]["mean_eval_full_interval_or_truth_contained_coverage_gap"],
                "0.4",
            )
            self.assertEqual(
                rows["mintx"]["mean_eval_full_interval_or_truth_contained_conversion_rate"],
                "0.5",
            )
            self.assertEqual(
                rows["rnaspades"]["mean_rank_eval_full_interval_or_truth_contained_coverage_gap"],
                "1",
            )
            self.assertEqual(
                rows["rnaspades"]["mean_rank_eval_full_transcript_kmer_conversion_rate"],
                "1",
            )

    def test_default_metrics_include_gene_isoform_classification(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            mintx = row("seed1", "mintx", "0.80", "1.0", "100", "500")
            trinity = row("seed1", "trinity", "0.80", "2.0", "200", "600")
            mintx.update(
                {
                    "eval_gene_isoform_called_truth_gene_recall": "1.0",
                    "eval_gene_isoform_called_truth_transcript_recall": "0.9",
                    "eval_gene_isoform_output_gene_group_purity": "1.0",
                    "eval_gene_isoform_output_gene_group_merge_rate": "0.0",
                    "eval_gene_isoform_truth_gene_split_rate": "0.0",
                    "eval_gene_isoform_same_output_gene_pair_precision": "1.0",
                    "eval_gene_isoform_same_truth_gene_pair_recall": "1.0",
                    "eval_gene_isoform_truth_transcript_overcall_rate": "0.0",
                    "eval_gene_isoform_multi_isoform_gene_complete_call_recall": "0.75",
                    "eval_gene_isoform_multi_isoform_gene_mean_best_isoform_fraction": "0.9",
                    "eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_multi_hit_output_gene_group_merge_rate": "0.0",
                    "eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_coverage_hit_output_gene_group_purity": "1.0",
                    "eval_gene_isoform_coverage_hit_output_gene_group_merge_rate": "0.0",
                }
            )
            trinity.update(
                {
                    "eval_gene_isoform_called_truth_gene_recall": "1.0",
                    "eval_gene_isoform_called_truth_transcript_recall": "1.0",
                    "eval_gene_isoform_output_gene_group_purity": "0.8",
                    "eval_gene_isoform_output_gene_group_merge_rate": "0.2",
                    "eval_gene_isoform_truth_gene_split_rate": "0.1",
                    "eval_gene_isoform_same_output_gene_pair_precision": "0.8",
                    "eval_gene_isoform_same_truth_gene_pair_recall": "0.9",
                    "eval_gene_isoform_truth_transcript_overcall_rate": "0.2",
                    "eval_gene_isoform_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_multi_isoform_gene_mean_best_isoform_fraction": "1.0",
                    "eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_multi_hit_output_gene_group_merge_rate": "0.1",
                    "eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_coverage_hit_output_gene_group_purity": "0.8",
                    "eval_gene_isoform_coverage_hit_output_gene_group_merge_rate": "0.1",
                }
            )
            write_tsv(summary, [mintx, trinity])
            out = root / "leaderboard.tsv"
            self.run_cli(
                "--summary", summary, "--out", out,
                "--quality-metric", "eval_gene_isoform_multi_isoform_gene_complete_call_recall",
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(
                rows["mintx"]["quality_metric"],
                "eval_gene_isoform_multi_isoform_gene_complete_call_recall",
            )
            self.assertEqual(rows["mintx"]["mean_eval_path_full_recall"], "0.8")
            self.assertEqual(rows["mintx"]["mean_eval_gene_isoform_output_gene_group_purity"], "1")
            self.assertEqual(rows["mintx"]["win_groups_eval_gene_isoform_output_gene_group_merge_rate"], "1")
            self.assertEqual(rows["mintx"]["mean_rank_eval_gene_isoform_truth_gene_split_rate"], "1")
            self.assertEqual(rows["mintx"]["win_groups_eval_gene_isoform_same_truth_gene_pair_recall"], "1")
            self.assertEqual(
                rows["trinity"]["win_groups_eval_gene_isoform_multi_isoform_gene_complete_call_recall"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["mean_eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["win_groups_eval_gene_isoform_multi_hit_output_gene_group_merge_rate"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["mean_eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["win_groups_eval_gene_isoform_coverage_hit_output_gene_group_merge_rate"],
                "1",
            )

    def test_pairs_tools_from_split_summary_files_by_dataset_identity(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "first.tsv"
            second = root / "second.tsv"
            mintx_row = row("seed1", "mintx", "0.80", "1.0", "100", "500")
            trinity_row = row("seed1", "trinity", "0.90", "10.0", "800", "900")
            mintx_row.update({"truth": "first/truth.fa", "left": "first/r1.fq", "right": "first/r2.fq"})
            trinity_row.update({"truth": "second/truth.fa", "left": "second/r1.fq", "right": "second/r2.fq"})
            write_tsv(first, [mintx_row])
            write_tsv(second, [trinity_row])
            out = root / "leaderboard.tsv"

            self.run_cli("--summary", first, "--summary", second, "--out", out)

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["trinity"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx"]["speed_win_groups"], "1")
            self.assertEqual(rows["mintx"]["rss_win_groups"], "1")


def row(dataset: str, tool: str, quality: str, seconds: str, rss: str, bases: str) -> dict[str, str]:
    return {
        "dataset": dataset,
        "tool": tool,
        "status": "ok",
        "seconds": seconds,
        "peak_rss_bytes": rss,
        "assembly_nonredundant_bases": bases,
        "eval_path_full_recall": quality,
    }


def variant_row(variant: str, quality: str, seconds: str) -> dict[str, str]:
    return {
        "dataset": "d1",
        "seed": "7",
        "tool": "mintx_multimin",
        "compare_variant": variant,
        "status": "ok",
        "seconds": seconds,
        "peak_rss_bytes": "100",
        "eval_path_full_recall": quality,
    }


def aggregate_row(tool: str, remap: str, seconds: str) -> dict[str, str]:
    return {
        "tool": tool,
        "statuses": "ok",
        "failed_runs": "0",
        "missing_runs": "0",
        "seconds_mean": seconds,
        "remap_overall_alignment_rate_mean": remap,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
