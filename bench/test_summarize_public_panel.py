#!/usr/bin/env python3
"""Tests for summarize_public_panel.py."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
import unittest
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
            )
            test.assertNotEqual(result.returncode, 0)
            test.assertEqual(result.stderr.strip(), f"--out {out} conflicts with input file {source}")
            test.assertEqual({path: path.read_bytes() for path in inputs}, before)
            test.assertFalse(missing.exists())


def run_panel(out: Path, *args: str | Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--out", out, *args],
        capture_output=True,
        text=True,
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
