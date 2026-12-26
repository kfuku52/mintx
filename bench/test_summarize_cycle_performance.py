#!/usr/bin/env python3
"""Tests for summarize_cycle_performance.py."""

from __future__ import annotations

import csv
import errno
import os
import subprocess
import sys
import tempfile
import unittest
from collections.abc import Callable
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import summarize_cycle_performance as cycle
else:
    import summarize_cycle_performance as cycle


SCRIPT = Path(__file__).with_name("summarize_cycle_performance.py")
CLI_TIMEOUT = 5


class WritePreparedOutputsTest(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "report.tsv"
        self.md = self.root / "report.md"
        self.out.write_bytes(b"old TSV")
        self.md.write_bytes(b"old Markdown")

    def write_reports(self) -> None:
        cycle.mintx_metrics.write_prepared_outputs(
            ("--out", self.out, b"new TSV"),
            ("--markdown-out", self.md, b"new Markdown"),
        )

    def assert_rejects_change(
        self, during: Path, change: Callable[[], object], affected: Path
    ) -> None:
        real_open = os.open

        def open_output(name, flags, mode=0o777):
            if Path(name) == during:
                change()
            return real_open(name, flags, mode)

        with patch.object(os, "open", open_output), self.assertRaises(SystemExit) as error:
            self.write_reports()
        flag = "--out" if affected == self.out else "--markdown-out"
        message = str(error.exception)
        self.assertTrue(message.startswith(f"{flag} {affected}"), message)
        self.assertEqual(len(message.splitlines()), 1)

    def test_preflight_prioritizes_conflicts_before_invalid_destinations(self) -> None:
        # A later input conflicting with --out outranks an earlier Markdown conflict.
        with self.assertRaises(SystemExit) as error:
            cycle.preflight_outputs(self.out, self.md, [self.md, self.out])
        self.assertEqual(
            str(error.exception), f"--out {self.out} conflicts with input file {self.out}"
        )

        # The first output is both a directory and an ancestor of the second.
        with self.assertRaises(SystemExit) as error:
            cycle.preflight_outputs(self.root, self.md, [self.md])
        self.assertEqual(
            str(error.exception), f"--markdown-out {self.md} conflicts with input file {self.md}"
        )
        with self.assertRaises(SystemExit) as error:
            cycle.preflight_outputs(self.root, self.md, [])
        self.assertEqual(
            str(error.exception), f"--markdown-out {self.md} conflicts with --out {self.root}"
        )

    def test_preflight_guards_both_reports_during_one_input_walk(self) -> None:
        first, second = self.root / "first.tsv", self.root / "second.tsv"
        originals = {first: b"tool\tseconds\nA\t1\n", second: b"tool\tseconds\nA\t2\n"}
        for path, data in originals.items():
            path.write_bytes(data)
        resolve = Path.resolve
        for md, affected in ((None, self.out), (self.md, self.out), (self.md, self.md)):
            flag = "--out" if affected == self.out else "--markdown-out"
            other = self.md if affected == self.out else self.out
            for change in ("symlink", "hardlink", "edit", "delete", "create", "peer"):
                with self.subTest(md=md, flag=flag, change=change):
                    target = other if change == "peer" else first
                    affected.unlink(missing_ok=True)
                    other.unlink(missing_ok=True)
                    if change != "create":
                        affected.write_bytes(b"old")
                    other.write_bytes(b"unchanged")
                    visited = []

                    def change_during_resolve(path, *args, **kwargs):
                        if path in originals:
                            visited.append(path)
                        if path != second or visited.count(second) > 1:
                            return resolve(path, *args, **kwargs)
                        if change in ("edit", "create"):
                            affected.write_bytes(b"other writer")
                        else:
                            affected.unlink()
                            if change == "hardlink":
                                os.link(target, affected)
                            elif change != "delete":
                                affected.symlink_to(target.name)
                        return resolve(path, *args, **kwargs)

                    with patch.object(Path, "resolve", change_during_resolve):
                        with self.assertRaises(SystemExit) as error:
                            cycle.preflight_outputs(self.out, md, [first, second])
                    self.assertIn(f"{flag} {affected}: destination changed", str(error.exception))
                    self.assertEqual(visited, [first, second])
                    for path, data in originals.items():
                        self.assertEqual(path.read_bytes(), data)
                    self.assertEqual(other.read_bytes(), b"unchanged")
                    if change == "delete":
                        self.assertFalse(os.path.lexists(affected))
                    elif change in ("edit", "create"):
                        self.assertEqual(affected.read_bytes(), b"other writer")
                    else:
                        self.assertTrue(affected.samefile(target))
                        self.assertEqual(affected.is_symlink(), change != "hardlink")

    def test_does_not_recreate_existing_output_deleted_at_open(self) -> None:
        self.assert_rejects_change(self.md, self.md.unlink, self.md)
        self.assertFalse(os.path.lexists(self.md))
        self.assertEqual(self.out.read_bytes(), b"old TSV")

    def test_rejects_empty_target_created_by_another_writer_at_open(self) -> None:
        target = self.root / "target"
        self.out.unlink()
        self.out.symlink_to(target.name)
        self.assert_rejects_change(target, lambda: target.open("xb").close(), self.out)
        self.assertEqual(self.out.readlink(), Path(target.name))
        self.assertEqual(target.read_bytes(), b"")
        self.assertEqual(self.md.read_bytes(), b"old Markdown")

    def test_second_open_failure_cleans_up_only_untouched_target_of_link_chain(self) -> None:
        link = self.root / "links" / "next"
        link.parent.mkdir()
        self.out.unlink()
        self.out.symlink_to("links/next")
        link.symlink_to("../target")
        target = self.root / "target"

        def fail_second_open():
            self.assertEqual(target.read_bytes(), b"")
            if touched:
                os.utime(target, (1, 1))
            raise PermissionError("second open blocked")

        for touched in (False, True):
            with self.subTest(touched=touched):
                self.assert_rejects_change(self.md, fail_second_open, self.md)
                self.assertEqual(self.out.readlink(), Path("links/next"))
                self.assertEqual(link.readlink(), Path("../target"))
                if touched:
                    self.assertEqual(target.read_bytes(), b"")
                    self.assertEqual(target.stat().st_mtime, 1)
                else:
                    self.assertFalse(os.path.lexists(target))
                self.assertEqual(self.md.read_bytes(), b"old Markdown")

    def test_checks_first_report_again_after_second_open(self) -> None:
        original = self.root / "original"
        os.link(self.out, original)

        # Force a distinct mtime for a same-size edit even on a coarse clock.
        os.utime(self.out, (1, 1))
        self.assert_rejects_change(self.md, lambda: self.out.write_bytes(b"edited!"), self.out)
        self.assertEqual(original.read_bytes(), b"edited!")
        self.assertEqual(self.md.read_bytes(), b"old Markdown")

        replacement = self.root / "replacement"
        replacement.write_bytes(b"another")
        self.assert_rejects_change(self.md, lambda: replacement.replace(self.out), self.out)
        self.assertEqual(original.read_bytes(), b"edited!")
        self.assertEqual(self.out.read_bytes(), b"another")
        self.assertEqual(self.md.read_bytes(), b"old Markdown")

        self.assert_rejects_change(self.md, self.out.unlink, self.out)
        self.assertFalse(os.path.lexists(self.out))
        self.assertEqual(self.md.read_bytes(), b"old Markdown")

    def test_rejects_second_redirected_during_its_open(self) -> None:
        valuable = self.root / "valuable"
        valuable.write_bytes(b"keep me")

        def redirect():
            self.md.unlink()
            if symlink:
                self.md.symlink_to(target.name)
            else:
                os.link(target, self.md)

        for target in (self.out, valuable):
            for symlink in (False, True):
                with self.subTest(target=target, symlink=symlink):
                    self.assert_rejects_change(self.md, redirect, self.md)
                    self.assertTrue(self.md.samefile(target))
                    self.assertEqual(self.md.is_symlink(), symlink)
                    self.assertEqual(self.out.read_bytes(), b"old TSV")
                    self.assertEqual(valuable.read_bytes(), b"keep me")
                    self.md.unlink()
                    self.md.write_bytes(b"old Markdown")

    def test_rejects_nonregular_descriptor_even_when_path_is_regular(self) -> None:
        real_open = os.open
        reader, writer = os.pipe()
        self.addCleanup(os.close, reader)
        with os.fdopen(writer, "wb") as pipe:
            def open_output(name, flags, mode=0o777):
                if Path(name) == self.md:
                    return os.dup(pipe.fileno())
                return real_open(name, flags, mode)

            with patch.object(os, "open", open_output), self.assertRaises(SystemExit) as error:
                self.write_reports()
        self.assertEqual(str(error.exception), f"--markdown-out {self.md} is not a regular file")
        self.assertEqual(self.out.read_bytes(), b"old TSV")
        self.assertEqual(self.md.read_bytes(), b"old Markdown")

    def test_snapshots_second_report_before_first_open(self) -> None:
        self.md.unlink()
        self.assert_rejects_change(self.out, self.md.touch, self.md)
        self.assertEqual(self.md.read_bytes(), b"")
        self.assertEqual(self.out.read_bytes(), b"old TSV")

        replacement = self.root / "replacement"
        replacement.write_bytes(b"other writer")
        self.assert_rejects_change(self.out, lambda: replacement.replace(self.md), self.md)
        self.assertEqual(self.md.read_bytes(), b"other writer")
        self.assertEqual(self.out.read_bytes(), b"old TSV")

    def test_rechecks_resolved_target_even_for_same_inode(self) -> None:
        target = self.root / "target"
        alias = self.root / "alias"
        self.out.rename(target)
        os.link(target, alias)
        self.out.symlink_to(target.name)

        def redirect():
            self.out.unlink()
            self.out.symlink_to(alias.name)

        self.assert_rejects_change(self.md, redirect, self.out)
        self.assertEqual(self.out.readlink(), Path(alias.name))
        self.assertEqual(target.read_bytes(), b"old TSV")
        self.assertEqual(self.md.read_bytes(), b"old Markdown")

    def test_rechecks_new_files_and_only_cleans_up_its_own_empty_files(self) -> None:
        self.out.unlink()
        self.md.unlink()
        self.assert_rejects_change(self.md, lambda: self.out.write_bytes(b"other writer"), self.out)
        self.assertEqual(self.out.read_bytes(), b"other writer")
        self.assertFalse(os.path.lexists(self.md))

        self.out.unlink()
        replacement = self.root / "replacement"
        replacement.touch()
        self.assert_rejects_change(self.md, lambda: replacement.replace(self.out), self.out)
        self.assertEqual(self.out.read_bytes(), b"")
        self.assertFalse(os.path.lexists(self.md))

    def test_creates_missing_parent_and_writes_through_dangling_link(self) -> None:
        existing = self.out
        self.out = self.root / "new" / ".." / existing.name
        self.md.unlink()
        self.md.symlink_to("notes")
        self.write_reports()
        self.assertTrue(self.out.samefile(existing))
        self.assertEqual(existing.read_bytes(), b"new TSV")
        self.assertEqual(self.md.readlink(), Path("notes"))
        self.assertEqual((self.root / "notes").read_bytes(), b"new Markdown")


class SummarizeCyclePerformanceTest(unittest.TestCase):
    def assert_rejected(self, *args: str, error: str) -> None:
        result = subprocess.run(
            [sys.executable, str(SCRIPT), *args], capture_output=True, text=True, timeout=CLI_TIMEOUT
        )
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertEqual(result.stdout, "")
        self.assertIn(error, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)

    def assert_writes_reports(self, source: Path, out: Path, md: Path) -> None:
        result = subprocess.run(
            [
                sys.executable, str(SCRIPT), "--snapshot", f"only={source}",
                "--out", str(out), "--markdown-out", str(md),
            ],
            capture_output=True, text=True, check=True, timeout=CLI_TIMEOUT,
        )
        self.assertEqual(result.stdout.splitlines(), [str(out), str(md)])
        self.assertEqual(result.stderr, "")
        self.assertEqual(read_tsv(out)[0]["current_seconds"], "1")
        self.assertIn("| A | seconds | 1s |  | 1s |  | 0 |", md.read_text())

    def test_reads_bom_and_quoted_cells_with_tool_label_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "snapshot.tsv"
            source.write_bytes(
                b'\xef\xbb\xbftool\ttool_label\tmean_seconds\t_source_path\r\n'
                b'"A\t""v1"""\t\t1\t"one\r\ntwo"\r\n'
                b'\r\n'
                b'"A\t""v1"""\t\t3\t"one\r\ntwo"\r\n'
                b'B\talias\t5\tother\r\n'
                b'\t\t9\tignored\r\n'
            )
            out = root / "report.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPT), "--snapshot", f"only={source}", "--out", str(out)],
                check=True, capture_output=True, timeout=CLI_TIMEOUT,
            )

            first, second = read_tsv(out)
            self.assertEqual(first["tool_label"], 'A\t"v1"')
            self.assertEqual(first["tool"], 'A\t"v1"')
            self.assertEqual(first["source_paths"], "one\r\ntwo")
            self.assertEqual(first["current_groups"], "2")
            self.assertEqual(first["current_seconds"], "2")
            self.assertEqual((second["tool_label"], second["tool"]), ("alias", "B"))

    def test_interleaved_tools_keep_distinct_summaries_and_metric_values(self) -> None:
        rows = [
            {"tool_label": "A", "report_x": "nan", "mean_report_x": "2", "x": "99", "source_paths": "z,b"},
            {"tool_label": "B", "tool": "A", "report_x": "100", "seconds": "7"},
            {"tool_label": "", "tool": "A", "report_x": "inf", "x_mean": "4", "_source_path": "b"},
            {"tool": "A", "report_x": "-inf", "seconds": "invalid"},
        ]
        snapshot = cycle.Snapshot("now", Path("now.tsv"), rows)
        self.assertEqual(cycle.summarize_by_tool(rows, "now.tsv"), snapshot.by_tool)
        self.assertEqual(
            snapshot.by_tool["A"],
            {"tool_label": "A", "tool": "A", "groups": 3, "source_paths": ["b", "now.tsv", "z"]},
        )
        self.assertEqual(cycle.snapshot_metric(snapshot, "A", "report_x"), 3)
        self.assertEqual(cycle.snapshot_metric(snapshot, "B", "report_x"), 100)
        self.assertIsNone(cycle.snapshot_metric(snapshot, "A", "seconds"))
        self.assertIsNone(cycle.snapshot_metric(snapshot, "missing", "report_x"))

        rows[0]["mean_report_x"] = "8"
        self.assertEqual(cycle.snapshot_metric(snapshot, "A", "report_x"), 6)

    def test_tool_names_are_checked_per_exact_label_and_snapshot(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            previous = root / "previous.tsv"
            current = root / "current.tsv"
            header = "tool\ttool_label\tseconds\n"
            baseline.write_text(header + "old\tsame\t7\n")
            previous.write_text(header + "prior\tsame\t5\nB\tother\t8\n")
            current.write_text(
                header + "\tsame\t1\n"
                "A\tSame\t11\n"
                "A\tsame\t3\n"
                "\tother\t9\n"
                "A\tsame\t5\n"
                "C\tsame \t13\n"
            )
            out = root / "report.tsv"
            md = root / "report.md"
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--snapshot", f"base={baseline}", "--snapshot", f"prev={previous}",
                    "--snapshot", f"now={current}", "--out", str(out), "--markdown-out", str(md),
                ],
                check=True, capture_output=True, timeout=CLI_TIMEOUT,
            )
            rows = read_tsv(out)
            self.assertEqual(
                [(r["tool_label"], r["tool"], r["current_groups"], r["current_seconds"]) for r in rows],
                [
                    ("Same", "A", "1", "11"),
                    ("other", "B", "1", "9"),
                    ("same", "A", "3", "3"),
                    ("same ", "C", "1", "13"),
                ],
            )
            self.assertIn("| same | seconds | 7s | 5s | 3s | -2s | -4s |", md.read_text())

    def test_explicit_empty_tool_label_has_metrics_but_no_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "snapshot.tsv"
            source.write_text(
                "tool_label\ttool\tseconds\t_source_path\n"
                "\t\t2\tignored\n"
                "\tA\t100\tother\n"
                "\t\t4\tignored\n"
            )
            out = root / "report.tsv"
            md = root / "report.md"
            subprocess.run(
                [
                    sys.executable, str(SCRIPT), "--snapshot", f"only={source}",
                    "--tool-label", "", "--tool-label", "missing",
                    "--out", str(out), "--markdown-out", str(md),
                ],
                check=True, capture_output=True, timeout=CLI_TIMEOUT,
            )
            empty, missing = read_tsv(out)
            self.assertEqual((empty["tool_label"], empty["tool"], empty["source_paths"]), ("", "", ""))
            self.assertEqual((empty["current_groups"], empty["current_seconds"]), ("0", "3"))
            self.assertEqual((missing["current_groups"], missing["current_seconds"]), ("0", ""))
            self.assertEqual(
                md.read_text().splitlines()[2:],
                ["|  | seconds | 3s |  | 3s |  | 0 |", "| missing | seconds |  |  |  |  |  |"],
            )

    def test_rejects_invalid_snapshots_before_writing_either_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            valid = root / "valid.tsv"
            valid.write_bytes(b"tool\tseconds\nA\t1\n")
            bad = root / "bad.tsv"
            fifo = root / "pipe"
            os.mkfifo(fifo)
            out = root / "report.tsv"
            md = root / "report.md"

            for source, data, error in (
                (bad, b"", "missing TSV header"),
                (bad, b"id\tseconds\nA\t1\n", "missing tool or tool_label header"),
                (bad, b"Tool\tTool_Label\n", "missing tool or tool_label header"),
                (
                    bad, b"tool\ttool_label\tseconds\nA\tsame\t1\nB\tsame\t99\n",
                    "tool_label 'same' has conflicting tools: 'A', 'B'",
                ),
                (bad, b"tool\t \nA\t1\n", "blank header in column 2"),
                (bad, b"tool\tseconds\tseconds\nA\t1\t2\n", "duplicate header 'seconds'"),
                (bad, b"tool\tseconds\nA\t1\nB\n", "line 3: expected 2 columns, got 1"),
                (bad, b"tool\tseconds\n\t1\t2\n", "line 2: expected 2 columns, got 3"),
                (bad, b'tool\tseconds\n"A\t1\n', "line 2: invalid TSV"),
                (bad, b"tool\tseconds\n\xff\t1\n", "invalid UTF-8"),
                (root / "missing.tsv", None, os.strerror(errno.ENOENT)),
                (root, None, "not a regular file"),
                (fifo, None, "not a regular file"),
            ):
                with self.subTest(source=source, error=error):
                    if data is not None:
                        source.write_bytes(data)
                    out.write_bytes(b"old TSV")
                    md.write_bytes(b"old Markdown")
                    self.assert_rejected(
                        "--snapshot", f"first={valid}",
                        "--snapshot", f"unused={source}",
                        "--snapshot", f"current={valid}",
                        "--previous-label", "first",
                        "--out", str(out), "--markdown-out", str(md),
                        error=f"{source}: {error}",
                    )
                    self.assertEqual(out.read_bytes(), b"old TSV")
                    self.assertEqual(md.read_bytes(), b"old Markdown")

    def test_rejects_invalid_tool_identity_before_creating_output_folders(self) -> None:
        header = b"tool\ttool_label\tseconds\n"
        conflict = "tool_label 'same' has conflicting tools: 'A', 'B'"
        for data, error in (
            (b"id\tseconds\n", "missing tool or tool_label header"),
            (header + b"A\tsame\t1\nB\tsame\t99\n", conflict),
            (header + b"B\tsame\t99\nA\tsame\t1\n", conflict),
            (
                header + b"A\t\t1\n\tA\t3\na\tA\t5\n",
                "tool_label 'A' has conflicting tools: 'A', 'a'",
            ),
            (
                header + b"A\tsame\t1\nA \tsame\t2\n",
                "tool_label 'same' has conflicting tools: 'A', 'A '",
            ),
            (
                header + b'"A\n1"\t"same\r\nlabel"\t1\n"B\r2"\t"same\r\nlabel"\t99\n',
                r"tool_label 'same\r\nlabel' has conflicting tools: 'A\n1', 'B\r2'",
            ),
        ):
            with self.subTest(data=data), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "bad\nsnapshot.tsv"
                source.write_bytes(data)
                out = root / "tables" / "report.tsv"
                md = root / "notes" / "report.md"
                self.assert_rejected(
                    "--snapshot", f"only={source}", "--tool-label", "same",
                    "--out", str(out), "--markdown-out", str(md),
                    error=f"{str(source)!r}: {error}",
                )
                self.assertFalse(out.parent.exists())
                self.assertFalse(md.parent.exists())

    def test_escapes_table_cells_only_in_markdown(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = "base|0\r\nstart"
            previous = "prev\\|1\rold"
            current = "now\\\\|2\nnew"
            tool = "A\\path\\|B\r\nC"
            metric = "size|a\\\\|b\rc\nd_bytes"
            args = [sys.executable, str(SCRIPT)]
            for index, label in enumerate((baseline, previous, current), 1):
                source = root / f"{index}.tsv"
                write_tsv(source, [{"tool_label": tool, metric: str(index * 1024)}])
                args.extend(["--snapshot", f"{label}={source}"])
            out = root / "report.tsv"
            md = root / "report.md"
            subprocess.run(
                [*args, "--metric", metric, "--out", str(out), "--markdown-out", str(md)],
                check=True, capture_output=True, timeout=CLI_TIMEOUT,
            )

            [result] = read_tsv(out)
            self.assertEqual(result["tool_label"], tool)
            self.assertEqual(result["baseline_cycle_label"], baseline)
            self.assertEqual(result["previous_label"], previous)
            self.assertEqual(result["current_label"], current)
            self.assertEqual(result[f"current_{metric}"], "3072")
            expected = (
                rb"| tool | metric | base\|0<br>start | prev\\\|1<br>old | now\\\\\|2<br>new | "
                rb"delta vs prev\\\|1<br>old | delta vs base\|0<br>start |" b"\n"
                b"|---|---:|---:|---:|---:|---:|---:|\n"
                rb"| A\path\\\|B<br>C | size\|a\\\\\|b<br>c<br>d_bytes | "
                b"1 KiB | 2 KiB | 3 KiB | +1 KiB | +2 KiB |\n"
            )
            self.assertEqual(md.read_bytes(), expected.replace(b"\n", os.linesep.encode()))

    def test_tsv_only_preserves_csv_bytes_and_stdout(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "one.tsv").write_bytes(b"tool\tseconds\nA\t1\n")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "--snapshot", 'β"\t=one.tsv', "--out", "report.tsv"],
                cwd=root, check=True, capture_output=True, timeout=CLI_TIMEOUT,
            )
            self.assertEqual(result.stdout, f"report.tsv{os.linesep}".encode())
            self.assertEqual(result.stderr, b"")
            self.assertEqual(set(root.iterdir()), {root / "one.tsv", root / "report.tsv"})
            self.assertEqual(
                (root / "report.tsv").read_bytes(),
                (
                    "tool_label\ttool\tcurrent_label\tprevious_label\tbaseline_cycle_label\t"
                    "current_groups\tprevious_groups\tbaseline_cycle_groups\tsource_paths\t"
                    "current_seconds\tprevious_seconds\tdelta_vs_previous_seconds\t"
                    "ratio_vs_previous_seconds\tbaseline_cycle_seconds\t"
                    "delta_vs_baseline_cycle_seconds\tratio_vs_baseline_cycle_seconds\r\n"
                    'A\tA\t"β""\t"\t\t"β""\t"\t1\t\t1\tone.tsv\t1\t\t\t\t1\t0\t1\r\n'
                ).encode("utf-8"),
            )

    def test_open_failure_preserves_existing_or_missing_other_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "one.tsv"
            source.write_bytes(b"tool\tseconds\nA\t1\n")
            broken = root / "broken"
            broken.symlink_to("missing/../target")
            readonly = root / "readonly"
            readonly.write_bytes(b"keep this report")
            readonly.chmod(0o444)
            targets = [(broken, errno.ENOENT)]
            if not os.access(readonly, os.W_OK):
                targets.append((readonly, errno.EACCES))
            existing = root / "existing"
            existing.write_bytes(b"old report")
            absent = root / "absent"

            for target, reason in targets:
                for flag, other_flag in (("--out", "--markdown-out"), ("--markdown-out", "--out")):
                    for other in (existing, absent):
                        with self.subTest(target=target, flag=flag, other=other):
                            self.assert_rejected(
                                "--snapshot", f"A={source}", flag, str(target), other_flag, str(other),
                                error=f"{flag} {target}: {os.strerror(reason)}",
                            )
                            self.assertEqual(existing.read_bytes(), b"old report")
                            self.assertFalse(os.path.lexists(absent))
                            self.assertEqual(readonly.read_bytes(), b"keep this report")
                            self.assertEqual(broken.readlink(), Path("missing/../target"))
                            self.assertFalse((root / "target").exists())

    def test_unencodable_snapshot_label_preserves_both_reports(self) -> None:
        for existing in (False, True):
            with self.subTest(existing=existing), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "one.tsv"
                source.write_bytes(b"tool\tseconds\nA\t1\n")
                out = root / "report.tsv"
                md = root / "report.md"
                if existing:
                    out.write_bytes(b"old TSV")
                    md.write_bytes(b"old Markdown")
                label = os.fsdecode(b"\xff")
                self.assert_rejected(
                    "--snapshot", f"{label}={source}", "--out", str(out), "--markdown-out", str(md),
                    error=f"--out {out}: 'utf-8' codec can't encode",
                )
                if existing:
                    self.assertEqual(out.read_bytes(), b"old TSV")
                    self.assertEqual(md.read_bytes(), b"old Markdown")
                else:
                    self.assertFalse(os.path.lexists(out))
                    self.assertFalse(os.path.lexists(md))

    def test_rejects_snapshot_link_created_during_tsv_render_without_markdown(self) -> None:
        render = cycle._render_tsv
        for symlink in (False, True):
            with self.subTest(symlink=symlink), tempfile.TemporaryDirectory() as tmp:
                source = Path(tmp) / "snapshot.tsv"
                source.write_bytes(b"tool\tseconds\nA\t1\n")
                out = Path(tmp) / "report.tsv"
                out.write_bytes(b"old TSV")

                def redirect(rows, metrics):
                    out.unlink()
                    if symlink:
                        out.symlink_to(source.name)
                    else:
                        os.link(source, out)
                    return render(rows, metrics)

                argv = [str(SCRIPT), "--snapshot", f"A={source}", "--out", str(out)]
                with patch.object(sys, "argv", argv), patch.object(cycle, "_render_tsv", redirect):
                    with self.assertRaises(SystemExit) as error:
                        cycle.main()
                self.assertIn(f"--out {out}: destination changed", str(error.exception))
                self.assertEqual(out.is_symlink(), symlink)
                self.assertTrue(out.samefile(source))
                self.assertEqual(source.read_bytes(), b"tool\tseconds\nA\t1\n")

    def test_checks_markdown_since_preflight_before_creating_tsv_parent(self) -> None:
        preflight = cycle.preflight_outputs
        for before, after in ((b"old", b"new"), (b"old", None), (None, b"")):
            with self.subTest(before=before, after=after), tempfile.TemporaryDirectory() as tmp:
                source = Path(tmp) / "snapshot.tsv"
                source.write_bytes(b"tool\tseconds\nA\t1\n")
                out = Path(tmp) / "new" / "report.tsv"
                md = Path(tmp) / "report.md"
                if before is not None:
                    md.write_bytes(before)
                    os.utime(md, (1, 1))  # Distinguish a same-size edit on coarse clocks.

                def change_after_preflight(*args):
                    checked = preflight(*args)
                    if after is None:
                        md.unlink()
                    else:
                        md.write_bytes(after)
                    return checked

                argv = [
                    str(SCRIPT), "--snapshot", f"A={source}", "--out", str(out),
                    "--markdown-out", str(md),
                ]
                with patch.object(sys, "argv", argv), patch.object(
                    cycle, "preflight_outputs", change_after_preflight
                ):
                    with self.assertRaises(SystemExit) as error:
                        cycle.main()
                self.assertIn(f"--markdown-out {md}: destination changed", str(error.exception))
                self.assertFalse(out.parent.exists())
                if after is None:
                    self.assertFalse(os.path.lexists(md))
                else:
                    self.assertEqual(md.read_bytes(), after)

    def test_rejects_either_output_aliasing_any_snapshot_before_writing(self) -> None:
        for flag, other_flag in (("--out", "--markdown-out"), ("--markdown-out", "--out")):
            for kind in ("same", "symlink", "hardlink", "missing"):
                with self.subTest(flag=flag, kind=kind), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    first = root / "first.tsv"
                    current = root / "current.tsv"
                    source = root / "unused.tsv"
                    other = root / "other"
                    first.write_bytes(b"tool\tseconds\nmintx\t3\n")
                    current.write_bytes(b"tool\tseconds\nmintx\t2\n")
                    original = b"tool\tseconds\nmintx\t1\n"
                    if kind != "missing":
                        source.write_bytes(original)
                    alias = alias_path(source, kind)
                    other.write_bytes(b"old report")

                    self.assert_rejected(
                        "--snapshot", f"first={first}",
                        "--snapshot", f"unused={source}",
                        "--snapshot", f"current={current}",
                        "--previous-label", "first",
                        flag, str(alias), other_flag, str(other),
                        error=f"{flag} {alias} conflicts with input file {source}",
                    )
                    self.assertEqual(other.read_bytes(), b"old report")
                    if kind == "missing":
                        self.assertFalse(source.exists())
                    else:
                        self.assertEqual(source.read_bytes(), original)

    def test_rejects_output_aliases_before_writing(self) -> None:
        for kind in ("same", "symlink", "hardlink", "missing", "dangling"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "snapshot.tsv"
                source.write_bytes(b"tool\tseconds\nmintx\t1\n")
                out = root / "report.tsv"
                if kind not in ("missing", "dangling"):
                    out.write_bytes(b"old report")
                md = alias_path(out, kind)

                self.assert_rejected(
                    "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                    error=f"--markdown-out {md} conflicts with --out {out}",
                )
                if kind in ("missing", "dangling"):
                    self.assertFalse(out.exists())
                else:
                    self.assertEqual(out.read_bytes(), b"old report")

    def test_rejects_invalid_destinations_before_writing_either_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "snapshot.tsv"
            source.write_bytes(b"tool\tseconds\nA\t1\n")
            other = root / "other"
            directory = root / "directory"
            directory.mkdir()
            blocker = root / "file"
            blocker.write_bytes(b"keep this file")
            blocked_link = root / "blocked"
            blocked_link.symlink_to(blocker / ".." / "report")
            fifo = root / "pipe"
            os.mkfifo(fifo)
            loop = root / "loop"
            loop.symlink_to(loop)
            dangling = root / "dangling"
            dangling.symlink_to("absent")
            with self.subTest(flag="--out", markdown=False):
                self.assert_rejected(
                    "--snapshot", f"only={source}", "--out", str(fifo), error=f"--out {fifo}",
                )

            for target in (
                directory,
                alias_path(directory, "symlink"),
                blocker / "nested" / "report",
                root / "missing" / ".." / "file" / ".." / "report",
                blocked_link,
                dangling / "report",
                fifo,
                alias_path(fifo, "symlink"),
                root / "missing" / ".." / "pipe",
                loop,
            ):
                for flag, other_flag in (("--out", "--markdown-out"), ("--markdown-out", "--out")):
                    with self.subTest(flag=flag, target=target):
                        other.write_bytes(b"old report")
                        self.assert_rejected(
                            "--snapshot", f"only={source}", flag, str(target), other_flag, str(other),
                            error=f"{flag} {target}",
                        )
                        self.assertEqual(other.read_bytes(), b"old report")
                        self.assertEqual(blocker.read_bytes(), b"keep this file")
                        self.assertEqual(source.read_bytes(), b"tool\tseconds\nA\t1\n")
                        self.assertFalse((root / "missing").exists())

    def test_rejects_either_output_as_an_ancestor_of_the_other(self) -> None:
        for kind in ("existing", "missing", "via_symlink", "dotdot", "case"):
            for tsv_parent in (True, False):
                with self.subTest(kind=kind, tsv_parent=tsv_parent), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    source = root / "snapshot.tsv"
                    source.write_bytes(b"tool\tseconds\nA\t1\n")
                    parent = root / "report"
                    if kind == "existing":
                        parent.write_bytes(b"old report")
                    base = parent
                    if kind == "via_symlink":
                        alias = root / "alias"
                        alias.symlink_to(root)
                        base = alias / "report"
                    elif kind == "dotdot":
                        base = parent / ".."
                    elif kind == "case":
                        base = root / "REPORT"
                    child = base / "nested" / "child"
                    out, md = (parent, child) if tsv_parent else (child, parent)
                    if kind == "case" and not (root / "SNAPSHOT.TSV").exists():
                        self.assert_writes_reports(source, out, md)
                        continue
                    self.assert_rejected(
                        "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                        error=f"--markdown-out {md} conflicts with --out {out}",
                    )
                    if kind == "existing":
                        self.assertEqual(parent.read_bytes(), b"old report")
                    else:
                        self.assertFalse(parent.exists())

    def test_missing_unicode_outputs_follow_local_filesystem_rules(self) -> None:
        for layout in ("same", "tsv_parent", "markdown_parent"):
            with self.subTest(layout=layout), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "cafe\u0301.tsv"
                original = b"tool\tseconds\nA\t1\n"
                source.write_bytes(original)
                before = list(root.iterdir())
                out = root / "r\u00e9port"
                md = root / "re\u0301port"
                if layout == "tsv_parent":
                    md /= "nested/report.md"
                elif layout == "markdown_parent":
                    out /= "nested/report.tsv"

                if (root / "caf\u00e9.tsv").exists():
                    self.assert_rejected(
                        "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                        error=f"--markdown-out {md} conflicts with --out {out}",
                    )
                    self.assertEqual(list(root.iterdir()), before)
                else:
                    self.assert_writes_reports(source, out, md)
                self.assertEqual(source.read_bytes(), original)

    def test_writes_nested_outputs_and_overwrites_regular_files_through_links(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "snapshot.tsv"
            source.write_bytes(b"tool\tseconds\nA\t1\n")
            out = root / "new" / "tables" / "report.tsv"
            md = root / "new" / "notes" / "report.md"
            self.assert_writes_reports(source, out, md)
            expected_tsv, expected_md = out.read_bytes(), md.read_bytes()
            out.write_bytes(b"old TSV")
            md.write_bytes(b"old Markdown")
            self.assert_writes_reports(source, alias_path(out, "symlink"), alias_path(md, "hardlink"))
            self.assertEqual(out.read_bytes(), expected_tsv)
            self.assertEqual(md.read_bytes(), expected_md)

    def test_rejects_duplicate_snapshot_label(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "first.tsv"
            last = root / "last.tsv"
            first.write_bytes(b"tool\tseconds\nmintx\t1\n")
            last.write_bytes(b"tool\tseconds\nmintx\t2\n")
            out = root / "report.tsv"
            md = root / "report.md"
            self.assert_rejected(
                "--snapshot", f"Cycle 1={first}", "--snapshot", f"Cycle 1={last}",
                "--out", str(out), "--markdown-out", str(md),
                error="duplicate snapshot label: 'Cycle 1'",
            )
            self.assertFalse(out.exists())
            self.assertFalse(md.exists())

    def test_rejects_metrics_that_overwrite_cycle_fields_before_writing(self) -> None:
        for metric in ("groups", "label"):
            with self.subTest(metric=metric), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "snapshot.tsv"
                source.write_text("tool\tseconds\tgroups\tlabel\nA\t1\t42\t99\n")
                out = root / "report.tsv"
                md = root / "report.md"
                out.write_bytes(b"old TSV")
                md.write_bytes(b"old Markdown")

                self.assert_rejected(
                    "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                    "--metric", "seconds", "--metric", metric,
                    error=f"--metric {metric!r} conflicts with built-in fields: current_{metric}",
                )
                self.assertEqual(out.read_bytes(), b"old TSV")
                self.assertEqual(md.read_bytes(), b"old Markdown")

    def test_repeated_selections_keep_first_seen_order_and_case(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "snapshot.tsv"
            source.write_text("tool\tseconds\tSeconds\nA\t1\t10\na\t2\t20\n")
            out = root / "report.tsv"
            md = root / "report.md"
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                    "--metric", "seconds", "--metric", "Seconds", "--metric", "seconds",
                    "--tool-label", "a", "--tool-label", "A", "--tool-label", "a",
                ],
                check=True,
                timeout=CLI_TIMEOUT,
            )

            with out.open(newline="") as handle:
                header, *rows = csv.reader(handle, delimiter="\t")
            self.assertEqual(len(header), len(set(header)))
            self.assertLess(header.index("current_seconds"), header.index("current_Seconds"))
            self.assertEqual([row[0] for row in rows], ["a", "A"])
            self.assertEqual(
                md.read_text().splitlines()[2:],
                [
                    "| a | seconds | 2s |  | 2s |  | 0 |",
                    "| a | Seconds | 20 |  | 20 |  | 0 |",
                    "| A | seconds | 1s |  | 1s |  | 0 |",
                    "| A | Seconds | 10 |  | 10 |  | 0 |",
                ],
            )

    def test_help_describes_snapshot_and_selection_rules(self) -> None:
        help_text = subprocess.check_output(
            [sys.executable, str(SCRIPT), "--help"], text=True, timeout=CLI_TIMEOUT
        )
        help_text = " ".join(help_text.lower().split()).replace("- ", "-")
        self.assertIn("labels must be unique", help_text)
        self.assertIn("tool or tool_label header", help_text)
        self.assertIn("tool_label if nonempty, otherwise tool", help_text)
        self.assertIn("at most one distinct nonempty tool name", help_text)
        self.assertIn("case-sensitive", help_text)
        self.assertEqual(help_text.count("first-seen order"), 2)
        self.assertEqual(help_text.count("exact duplicates are ignored"), 2)
        self.assertIn("built-in fields", help_text)
        self.assertIn("overflows, only that cell is left blank", help_text)

    def test_distinct_labels_can_share_a_snapshot_and_use_ten_cycle_label(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "first.tsv"
            current = root / "current.tsv"
            first.write_bytes(b"tool\tseconds\nmintx\t1\n")
            current.write_bytes(b"tool\tseconds\nmintx\t2\n")
            out = root / "report.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--snapshot", f"first={first}",
                    "--snapshot", f"baseline={first}",
                    "--snapshot", f"current={current}",
                    "--previous-label", "first",
                    "--ten-cycle-label", "baseline",
                    "--out", str(out),
                ],
                check=True,
                timeout=CLI_TIMEOUT,
            )
            result = read_tsv(out)[0]
            self.assertEqual(result["baseline_cycle_label"], "baseline")
            self.assertEqual(result["previous_label"], "first")
            self.assertEqual(result["current_label"], "current")
            self.assertEqual(result["delta_vs_baseline_cycle_seconds"], "1")

    def test_compares_current_against_previous_and_baseline_cycle_snapshots(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            prev = root / "previous.tsv"
            current = root / "current.tsv"
            write_tsv(
                baseline,
                [
                    row("mintx", "0.37", "0.67", "0.15", "14000000"),
                    row("rnaspades", "0.53", "0.57", "1.8", "90000000"),
                ],
            )
            write_tsv(prev, [row("mintx", "0.40", "0.67", "0.45", "45000000")])
            write_tsv(current, [row("mintx", "0.42", "0.69", "0.44", "44000000")])

            out = root / "cycle.tsv"
            md = root / "cycle.md"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--snapshot",
                    f"Cycle 35={baseline}",
                    "--snapshot",
                    f"Cycle 44={prev}",
                    "--snapshot",
                    f"Cycle 45={current}",
                    "--out",
                    str(out),
                    "--markdown-out",
                    str(md),
                    "--tool-label",
                    "mintx",
                    "--metric",
                    "eval_full_interval_or_truth_contained_recall",
                    "--metric",
                    "eval_mean_transcript_coverage",
                    "--metric",
                    "seconds",
                    "--metric",
                    "peak_rss_bytes",
                ],
                check=True,
                timeout=CLI_TIMEOUT,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row_out = rows[0]
            self.assertEqual(row_out["current_eval_full_interval_or_truth_contained_recall"], "0.42")
            self.assertEqual(
                row_out["delta_vs_previous_eval_full_interval_or_truth_contained_recall"],
                "0.02",
            )
            self.assertEqual(
                row_out["delta_vs_baseline_cycle_eval_full_interval_or_truth_contained_recall"],
                "0.05",
            )
            self.assertEqual(row_out["ratio_vs_previous_seconds"], "0.977777777778")
            markdown = md.read_text()
            self.assertIn(
                "| tool | metric | Cycle 35 | Cycle 44 | Cycle 45 | delta vs Cycle 44 | delta vs Cycle 35 |",
                markdown,
            )
            self.assertIn("42.0%", markdown)
            self.assertIn("-0.01s", markdown)

    def test_overflow_leaves_only_the_affected_cells_blank(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            header = "tool\tscore\tseconds\tcustom_recall\tcoverage\n"
            (root / "old.tsv").write_text(
                header + "A\t-1e308\t1e-320\t0.5\t-1e306\nB\t1e308\t1e-320\t0.5\t1e306\n"
            )
            (root / "new.tsv").write_text(
                header + "A\t1e308\t3\t1e308\t1e306\nB\t-1e308\t-3\t-1e308\t-1e306\n"
            )
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--snapshot", "old=old.tsv", "--snapshot", "new=new.tsv",
                    "--metric", "score", "--metric", "seconds", "--metric", "custom_recall",
                    "--metric", "coverage", "--out", "report.tsv", "--markdown-out", "report.md",
                ],
                cwd=root, check=True, timeout=CLI_TIMEOUT,
            )

            positive, negative = read_tsv(root / "report.tsv")
            markdown = (root / "report.md").read_text().splitlines()
            percent = f"{1e308:.1f}%"
            for result, sign, opposite in [(positive, "", "-"), (negative, "-", "")]:
                tool = result["tool_label"]
                self.assertEqual(result["current_score"], f"{sign}1e+308")
                self.assertEqual(result["current_custom_recall"], f"{sign}1e+308")
                for reference in ("previous", "baseline_cycle"):
                    self.assertEqual(result[f"{reference}_score"], f"{opposite}1e+308")
                    self.assertEqual(result[f"delta_vs_{reference}_score"], "")
                    self.assertEqual(result[f"ratio_vs_{reference}_score"], "-1")
                    self.assertEqual(result[f"ratio_vs_{reference}_seconds"], "")
                    self.assertEqual(result[f"delta_vs_{reference}_seconds"], f"{sign}3")
                    self.assertEqual(result[f"delta_vs_{reference}_custom_recall"], f"{sign}1e+308")
                    self.assertEqual(result[f"ratio_vs_{reference}_custom_recall"], "")
                    self.assertEqual(result[f"delta_vs_{reference}_coverage"], f"{sign}2e+306")
                self.assertIn(f"| {tool} | custom_recall | 50.0% | 50.0% |  |  |  |", markdown)
                previous = f"{opposite}{percent}"
                self.assertIn(
                    f"| {tool} | coverage | {previous} | {previous} | {sign}{percent} |  |  |",
                    markdown,
                )

    def test_reads_leaderboard_mean_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            write_tsv(
                baseline,
                [
                    {
                        "tool_label": "mintx_readext",
                        "tool": "mintx_readext",
                        "mean_eval_full_interval_or_truth_contained_recall": "0.40",
                        "mean_seconds": "1.2",
                    }
                ],
            )
            write_tsv(
                current,
                [
                    {
                        "tool_label": "mintx_readext",
                        "tool": "mintx_readext",
                        "mean_eval_full_interval_or_truth_contained_recall": "0.41",
                        "mean_seconds": "1.1",
                    }
                ],
            )
            out = root / "cycle.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--snapshot",
                    f"Cycle 35={baseline}",
                    "--snapshot",
                    f"Cycle 45={current}",
                    "--out",
                    str(out),
                    "--metric",
                    "eval_full_interval_or_truth_contained_recall",
                    "--metric",
                    "seconds",
                ],
                check=True,
                timeout=CLI_TIMEOUT,
            )

            row_out = read_tsv(out)[0]
            self.assertEqual(row_out["previous_groups"], "1")
            self.assertEqual(row_out["previous_eval_full_interval_or_truth_contained_recall"], "0.4")
            self.assertEqual(row_out["current_seconds"], "1.1")
            self.assertEqual(row_out["baseline_cycle_label"], "Cycle 35")


def alias_path(target: Path, kind: str) -> Path:
    if kind in ("same", "missing"):
        return target
    alias = target.with_suffix(".alias")
    if kind == "hardlink":
        alias.hardlink_to(target)
    else:
        alias.symlink_to(target)
    return alias


def row(
    tool: str,
    recall: str,
    coverage: str,
    seconds: str,
    rss: str,
) -> dict[str, str]:
    return {
        "tool": tool,
        "eval_full_interval_or_truth_contained_recall": recall,
        "eval_mean_transcript_coverage": coverage,
        "seconds": seconds,
        "peak_rss_bytes": rss,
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
