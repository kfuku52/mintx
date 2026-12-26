#!/usr/bin/env python3
"""Tests for summarize_public_panel.py."""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest
from collections.abc import Callable
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_public_panel.py")


class SummarizePublicPanelTest(unittest.TestCase):
    def test_remap_tool_provenance_is_kept_near_remap_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = root / "metadata.json"
            summary = root / "summary.aggregate.tsv"
            out = root / "panel.tsv"
            metadata.write_text(
                json.dumps(
                    {
                        "accession": "DRRTEST",
                        "pairs_written": 123,
                        "metadata": {"scientific_name": "Example species"},
                    }
                )
            )
            write_tsv(
                summary,
                [
                    {
                        "tool": "mintx_adaptive",
                        "runs": "3",
                        "ok_runs": "3",
                        "seconds_mean": "1.23",
                        "remap_overall_alignment_rate_mean": "0.5",
                        "remap_per_assembly_mbase_mean": "2.5",
                        "assembly_mbase_per_remap_mean": "0.4",
                        "remap_bowtie2": "/opt/env/bin/bowtie2",
                        "remap_bowtie2_build": "/opt/env/bin/bowtie2-build",
                        "remap_index_command": "/opt/env/bin/bowtie2-build asm.fa idx",
                        "remap_command": "/opt/env/bin/bowtie2 -x idx -U reads.fq",
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--aggregate",
                    "DRRTEST",
                    str(metadata),
                    str(summary),
                ],
                check=True,
                timeout=5,
            )

            header = out.read_text().splitlines()[0].split("\t")
            rows = read_tsv(out)
            self.assertEqual(rows[0]["tool_variant"], "default")
            self.assertEqual(rows[0]["tool_label"], "mintx_adaptive")
            self.assertEqual(rows[0]["remap_bowtie2"], "/opt/env/bin/bowtie2")
            self.assertEqual(rows[0]["remap_bowtie2_build"], "/opt/env/bin/bowtie2-build")
            self.assertEqual(rows[0]["remap_index_command"], "/opt/env/bin/bowtie2-build asm.fa idx")
            self.assertEqual(rows[0]["remap_command"], "/opt/env/bin/bowtie2 -x idx -U reads.fq")
            self.assertLess(
                header.index("remap_bowtie2"),
                header.index("report_adaptive_variant"),
            )

    def test_source_and_explicit_variants_override_stale_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = root / "metadata.json"
            aggregate = root / "summary.aggregate.tsv"
            single = root / "summary.tsv"
            out = root / "panel.tsv"
            metadata.write_text(json.dumps({"accession": "from-json", "pairs_written": 42}))
            stale = {
                "tool": "demo",
                "dataset": "old",
                "summary_kind": "old",
                "summary_path": "old.tsv",
                "tool_variant": "old",
                "tool_label": "Old label",
            }
            write_tsv(
                aggregate,
                [{**stale, "accession": "from-row", "seconds_mean": "2.5", "note": "keep"}],
            )
            write_tsv(single, [{"tool": "other"}, {**stale, "seconds": "1.5", "status": "ok"}])

            result = run_panel(
                out,
                "--aggregate", "A", metadata, aggregate,
                "--single", "B", metadata, single, "demo",
                "--tool-variant", aggregate, "demo", "fast",
                "--tool-variant", single, "demo", "default",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            repeated, once = read_tsv(out)
            fields = ("dataset", "summary_kind", "summary_path", "tool_variant", "tool_label")
            self.assertEqual(
                tuple(repeated[key] for key in fields),
                ("A", "aggregate", str(aggregate), "fast", "demo:fast"),
            )
            self.assertEqual(
                tuple(once[key] for key in fields),
                ("B", "single", str(single), "default", "demo"),
            )
            self.assertEqual(repeated["accession"], "from-row")
            self.assertEqual(once["accession"], "from-json")
            self.assertEqual(once["pairs_written"], "42")
            self.assertEqual(repeated["seconds_mean"], "2.5")
            self.assertEqual(once["seconds_mean"], "1.5")
            self.assertEqual((once["runs"], once["ok_runs"]), ("1", "1"))
            self.assertEqual(repeated["note"], "keep")
            self.assertEqual(list(once)[-4:], ["summary_path", "note", "seconds", "status"])

    def test_unmatched_variant_and_label_fall_back_independently(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = root / "metadata.json"
            summary = root / "summary.aggregate.tsv"
            out = root / "panel.tsv"
            metadata.write_text("{}")
            write_tsv(
                summary,
                [
                    {"tool": "a", "tool_variant": "fast", "tool_label": "Custom A"},
                    {"tool": "b", "tool_variant": "slow"},
                    {"tool": "c", "tool_label": "Custom C"},
                    {"tool": "d"},
                ],
            )
            result = run_panel(
                out,
                "--aggregate", "A", metadata, summary,
                "--tool-variant", summary, "other", "unused",
                "--tool-variant", root / "other.tsv", "a", "unused",
                "--tool-variant", out, "a", "unused",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                [(row["tool_variant"], row["tool_label"]) for row in read_tsv(out)],
                [("fast", "Custom A"), ("slow", "b:slow"), ("default", "Custom C"), ("default", "d")],
            )

    def test_output_cannot_overwrite_repeated_inputs(self) -> None:
        for flag, tool in [("--aggregate", []), ("--single", ["demo"])]:
            with self.subTest(flag=flag), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                meta1, tsv1 = root / "first.json", root / "first.tsv"
                meta2, tsv2 = root / "second.json", root / "second.tsv"
                for metadata, summary in [(meta1, tsv1), (meta2, tsv2)]:
                    metadata.write_bytes(b"{}\n")
                    summary.write_bytes(b"tool\ndemo\n")
                assert_output_conflicts(
                    self, SCRIPT, [meta1, tsv1, meta2, tsv2],
                    [flag, "A", meta1, tsv1, *tool, flag, "B", meta2, tsv2, *tool],
                )

    def test_nonregular_summary_and_metadata_preserve_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata, summary, out = root / "meta.json", root / "summary.tsv", root / "panel.tsv"
            metadata.write_bytes(b"{}")
            summary.write_bytes(b"tool\ndemo\n")
            out.write_bytes(b"previous panel\n")
            fifo, link = root / "fifo", root / "link"
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            for path in (fifo, link, root):
                for inputs in ((metadata, path), (path, summary)):
                    with self.subTest(inputs=inputs):
                        result = run_panel(out, "--aggregate", "A", *inputs)
                        self.assertEqual(result.returncode, 1)
                        self.assertEqual(result.stdout, "")
                        self.assertNotIn("Traceback", result.stderr)
                        self.assertIn(f"{path}: not a regular file", result.stderr)
                        self.assertEqual(out.read_bytes(), b"previous panel\n")

    def test_unencodable_dataset_preserves_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata, summary, out = root / "meta.json", root / "summary.tsv", root / "panel.tsv"
            metadata.write_bytes(b"{}")
            summary.write_bytes(b"tool\ndemo\n")
            out.write_bytes(b"previous panel\n")
            result = run_panel(out, "--aggregate", b"bad\xff", metadata, summary)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout, "")
            self.assertNotIn("Traceback", result.stderr)
            self.assertIn(f"--out {out}", result.stderr)
            self.assertEqual(out.read_bytes(), b"previous panel\n")

    def test_report_paths_with_linked_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata, summary = root / "meta.json", root / "summary.tsv"
            (root / "data.json").write_bytes(b"{}")
            (root / "data.tsv").write_bytes(b"tool\ndemo\n")
            metadata.symlink_to(root / "data.json")
            summary.symlink_to(root / "data.tsv")
            assert_report_paths(self, root, lambda out: run_panel(out, "--aggregate", "A", metadata, summary))

    def test_single_requires_one_match_before_writing_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = root / "metadata.json"
            summary = root / "summary.tsv"
            out = root / "panel.tsv"
            metadata.write_text("{}")
            write_tsv(summary, [{"tool": "dup"}, {"tool": "unique"}, {"tool": "dup"}])
            for tool, diagnostic in [("dup", "multiple rows"), ("missing", "no row")]:
                with self.subTest(tool=tool):
                    out.write_bytes(b"previous panel\n")
                    result = run_panel(
                        out,
                        "--single", "A", metadata, summary, "unique",
                        "--single", "B", metadata, summary, tool,
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(f"{summary}: {diagnostic} for tool {tool!r}", result.stderr)
                    self.assertEqual(out.read_bytes(), b"previous panel\n")

    def test_invalid_summary_in_either_mode(self) -> None:
        cases = [
            (b"", 1, "missing header"),
            (b"tool\tseconds_mean\tseconds_mean\ndemo\t1\t2\n", 1, "duplicate header 'seconds_mean'"),
            (b"tool\ttool\ndemo\tdemo\n", 1, "duplicate header 'tool'"),
            (b"tool\tnote\tnote\ndemo\ta\tb\n", 1, "duplicate header 'note'"),
            (b"tool\t\ndemo\t1\n", 1, "blank header"),
            (b"tool\t  \ndemo\t1\n", 1, "blank header"),
            (b"seconds_mean\n1\n", 1, "missing required 'tool' column"),
            (b"tool\tnote\ndemo\tok\n\tbad\n", 3, "blank tool"),
            (b"tool\ndemo\n   \n", 3, "blank tool"),
            (b"note\ttool\nok\tdemo\nshort\n", 3, "blank tool"),
            (b"tool\tnote\ndemo\tok\nother\tbad\textra\n", 3, "extra cells"),
            (b'tool\tnote\ndemo\t"a\nb"\n\nother\tok\t\n', 5, "extra cells"),
            (b'tool\tnote\ndemo\t"unterminated\n', 2, "invalid TSV"),
            (b"tool\tnote\r\ndemo\t\xff\r\n", 2, "invalid UTF-8"),
        ]
        for data, line, reason in cases:
            with self.subTest(data=data):
                self.assert_invalid_input("summary.tsv", data, line, reason)

    def test_invalid_metadata_in_either_mode(self) -> None:
        cases = [
            (b'{\n"metadata": }\n', 2, "invalid JSON at column 13"),
            (b'{\r"metadata": }\r', 2, "invalid JSON at column 13"),
            (b'{"accession": "\\ud800"}', None, "invalid Unicode in accession"),
            (b"[]", None, "JSON object"),
            (b'{"metadata": null}', None, "metadata must be an object"),
            (b'{"metadata": []}', None, "metadata must be an object"),
            (b'{\n"accession": "\xff"}', 2, "invalid UTF-8"),
        ]
        for data, line, reason in cases:
            with self.subTest(data=data):
                self.assert_invalid_input("metadata.json", data, line, reason)

    def test_duplicate_keys_and_nonfinite_numbers_in_either_mode(self) -> None:
        cases = [
            (b'{"accession": "first", "accession": "second"}', "duplicate key"),
            (b'{"metadata": {}, "metadata": {"run_accession": "second"}}', "duplicate key"),
            (b'{"metadata": {"scientific_name": "first", "scientific_name": "second"}}', "duplicate key"),
            (br'{"unused": [{"id": 1, "\u0069d": 2}]}', "duplicate key"),
            (b'{"pairs_written": 1e400}', "non-finite number"),
            (b'{"unused": [{"value": -1.5E+400}]}', "non-finite number"),
            (b'{"pairs_written": NaN}', "non-finite number"),
            (b'{"pairs_written": Infinity}', "non-finite number"),
            (b'{"pairs_written": -Infinity}', "non-finite number"),
        ]
        for data, reason in cases:
            with self.subTest(data=data):
                self.assert_invalid_input("metadata.json", data, None, f"invalid JSON: {reason}", exact=True)

    def assert_invalid_input(
        self, name: str, data: bytes, line: int | None, reason: str, *, exact: bool = False
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata, summary = root / "good.json", root / "good.tsv"
            metadata.write_bytes(b"{}")
            summary.write_bytes(b"tool\ndemo\n")
            bad = root / name
            bad.write_bytes(data)
            source = f"{bad}:{line}:" if line else f"{bad}:"
            first = ["--aggregate", "A", metadata, summary]
            if name == "summary.tsv":
                summary = bad
            else:
                metadata = bad
            for flag, tool in [("--aggregate", []), ("--single", ["demo"])]:
                for existing in (True, False):
                    with self.subTest(flag=flag, existing=existing):
                        out = root / (flag if existing else "new") / "panel.tsv"
                        if existing:
                            out.parent.mkdir()
                            out.write_bytes(b"previous panel\n")
                        result = run_panel(out, *first, flag, "B", metadata, summary, *tool)
                        self.assertNotEqual(result.returncode, 0)
                        self.assertEqual(result.stdout, "")
                        self.assertNotIn("Traceback", result.stderr)
                        if exact:
                            self.assertEqual(result.stderr, f"{source} {reason}\n")
                        else:
                            self.assertIn(source, result.stderr)
                            self.assertIn(reason, result.stderr)
                        if existing:
                            self.assertEqual(out.read_bytes(), b"previous panel\n")
                        else:
                            self.assertFalse(out.parent.exists())

    def test_metadata_preserves_numbers_text_and_separate_key_scopes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            aggregate, single = root / "aggregate.json", root / "single.json"
            summary, out = root / "summary.tsv", root / "panel.tsv"
            large_integer = 10**400 + 1
            data = {
                "accession": "1e400",
                "pairs_written": large_integer,
                "scientific_name": "ignored",
                "metadata": {"run_accession": "fallback", "scientific_name": "nested"},
            }
            aggregate.write_text(json.dumps(data), encoding="utf-8-sig")
            single.write_text('{"pairs_written": 1.25e2, "unused": [{"id": 1}, {"id": 2}]}')
            write_tsv(summary, [{"tool": "demo"}])
            result = run_panel(
                out,
                "--aggregate", "A", aggregate, summary,
                "--single", "B", single, summary, "demo",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            repeated, once = read_tsv(out)
            self.assertEqual(repeated["accession"], "1e400")
            self.assertEqual(repeated["scientific_name"], "nested")
            self.assertEqual(repeated["pairs_written"], str(large_integer))
            self.assertEqual(once["pairs_written"], "125.0")

    def test_bom_and_optional_fields_across_summaries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = root / "metadata.json"
            aggregate, single = root / "aggregate.tsv", root / "single.tsv"
            out = root / "panel.tsv"
            metadata.write_text(
                '{"metadata": {"run_accession": "A1", "scientific_name": "Café"}}',
                encoding="utf-8-sig",
            )
            aggregate.write_text(
                'tool\tcomment\tseconds_mean\toptional\n'
                'demo\t"one\ttwo\nthree"\t0\n'
                'demo\t\t\tkeep\n',
                encoding="utf-8-sig",
            )
            single.write_text(
                "status\ttool\tseconds\textra\nok\t demo \nok\tdemo\t1.5\t  α  \n",
                encoding="utf-8-sig",
            )
            result = run_panel(
                out,
                "--aggregate", "A", metadata, aggregate,
                "--single", "B", metadata, single, "demo",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, f"{out}\n")
            first, second, once = read_tsv(out)
            self.assertEqual(first["comment"], "one\ttwo\nthree")
            self.assertEqual((first["seconds_mean"], first["optional"]), ("0", ""))
            self.assertEqual((second["seconds_mean"], second["optional"]), ("", "keep"))
            self.assertEqual((once["accession"], once["scientific_name"]), ("A1", "Café"))
            self.assertEqual((once["seconds_mean"], once["extra"]), ("1.5", "  α  "))
            self.assertEqual(
                list(once)[-6:], ["summary_path", "comment", "extra", "optional", "seconds", "status"]
            )


def assert_report_paths(
    test: unittest.TestCase, root: Path, run: Callable[[Path], subprocess.CompletedProcess[str]]
) -> None:
    fifo, link, missing = root / "fifo", root / "link", root / "new"
    os.mkfifo(fifo)
    link.symlink_to(fifo)
    target = root / "existing.tsv"
    target.write_bytes(b"previous report\n")
    for out, reason in [
        (root, "regular file"),
        (fifo, "regular file"),
        (link, "regular file"),
        (missing / ".." / "fifo", "regular file"),
        (target / "out.tsv", "not a directory"),
    ]:
        with test.subTest(out=out):
            result = run(out)
            test.assertEqual(result.returncode, 1)
            test.assertEqual(result.stdout, "")
            test.assertNotIn("Traceback", result.stderr)
            test.assertIn(f"--out {out}", result.stderr)
            test.assertIn(reason, result.stderr)
            test.assertFalse(missing.exists())
            test.assertEqual(target.read_bytes(), b"previous report\n")

    out, alias = root / "report.tsv", root / "alias.tsv"
    out.symlink_to(target)
    alias.hardlink_to(target)
    result = run(out)
    test.assertEqual(result.returncode, 0, result.stderr)
    test.assertEqual(result.stdout, f"{out}\n")
    test.assertTrue(out.is_symlink())
    test.assertTrue(out.samefile(alias))
    test.assertEqual(alias.read_bytes().count(b"\r\n"), 2)
    test.assertEqual(read_tsv(alias)[0]["tool"], "demo")


def assert_output_conflicts(
    test: unittest.TestCase, script: Path, inputs: list[Path], args: list[str | Path]
) -> None:
    before = {source: source.read_bytes() for source in inputs}
    root = inputs[-1].parent
    symlink, hardlink = root / "symlink", root / "hardlink"
    symlink.symlink_to(inputs[-2])
    hardlink.hardlink_to(inputs[-1])
    cases = [(source, source, args) for source in inputs]
    cases.extend([(symlink, inputs[-2], args), (hardlink, inputs[-1], args)])

    # Detect the conflict before reading the missing first input or creating the output directory.
    missing = root / "missing"
    unreadable = [missing if arg == inputs[0] else arg for arg in args]
    cases.append((missing / ".." / inputs[-1].name, inputs[-1], unreadable))
    for out, source, options in cases:
        with test.subTest(out=out):
            result = subprocess.run(
                [sys.executable, script, *options, "--out", out],
                cwd=root,
                capture_output=True,
                text=True,
                timeout=5,
            )
            test.assertNotEqual(result.returncode, 0)
            test.assertEqual(result.stderr.strip(), f"--out {out} conflicts with input file {source}")
            test.assertEqual({path: path.read_bytes() for path in inputs}, before)
            test.assertFalse(missing.exists())


def run_panel(out: Path, *args: str | bytes | Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--out", out, *args],
        capture_output=True,
        text=True,
        timeout=5,
    )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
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
