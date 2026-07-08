#!/usr/bin/env python3
"""Tests for probe_terminal_zero_support_trims.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_terminal_zero_support_trims.py")


class ProbeTerminalZeroSupportTrimsTest(unittest.TestCase):
    def test_appends_conservative_zero_support_trim(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">source\nCCCCATGATG\n>near\nCATGATG\n")
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--min-best-other-jaccard",
                    "0.1",
                ],
                check=True,
            )

            candidate_rows = read_tsv(candidates)
            selected = [row for row in candidate_rows if row["selected"] == "1"]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["record"].split()[0], "source")
            self.assertEqual(selected[0]["trim_bases"], "1")
            self.assertIn(">terminal_zero_support_trim|source=source|side=left|trim=1\nCCCATGATG\n", out.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "1")

    def test_appends_bounded_trim_window(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">source\nCCCCATGATG\n>near\nCATGATG\n")
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--emit-trim-window-after",
                    "2",
                ],
                check=True,
            )

            fasta = out.read_text()
            self.assertIn(">terminal_zero_support_trim|source=source|side=left|trim=1\nCCCATGATG\n", fasta)
            self.assertIn(">terminal_zero_support_trim|source=source|side=left|trim=2\nCCATGATG\n", fasta)
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=left|trim=3\n", fasta)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "2")
            self.assertEqual(summary_row["duplicate_records"], "1")
            self.assertEqual(summary_row["emit_trim_window_after"], "2")

    def test_record_token_and_side_filter_selection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">source source_sink_selected_tail_prefix\nCCCCATGATG\n>near\nCATGATG\n")
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--require-record-token",
                    "source_sink_selected_tail_prefix",
                    "--allowed-side",
                    "right",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(candidates) if row["selected"] == "1"]
            self.assertEqual(selected, [])
            reasons = {row["reason"] for row in read_tsv(candidates)}
            self.assertIn("side_filtered", reasons)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "0")

    def test_emit_trim_offset_limits_window_to_selected_offsets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">source\nCCCCATGATG\n>near\nCATGATG\n")
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--emit-trim-window-after",
                    "3",
                    "--emit-trim-offset",
                    "1",
                ],
                check=True,
            )

            fasta = out.read_text()
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=left|trim=1\n", fasta)
            self.assertIn(">terminal_zero_support_trim|source=source|side=left|trim=2\nCCATGATG\n", fasta)
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=left|trim=3\n", fasta)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["emit_trim_offsets"], "1")

    def test_source_sink_bases_offset_uses_header_bases_value(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_prefix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CCCCATGATG\n"
                ">near\n"
                "CATGATG\n"
            )
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--emit-source-sink-bases-offset",
                ],
                check=True,
            )

            fasta = out.read_text()
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=left|trim=1\n", fasta)
            self.assertIn(">terminal_zero_support_trim|source=source|side=left|trim=2\nCCATGATG\n", fasta)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["emit_source_sink_bases_offset"], "1")

    def test_source_sink_side_bases_offset_uses_suffix_for_right_trim(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_suffix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CATGATGCCCC\n"
                ">near\n"
                "CATGATG\n"
            )
            reads.write_text("@r1\nCATGATG\n+\nIIIIIII\n@r2\nCATGATG\n+\nIIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "3",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--emit-source-sink-side-bases-offset",
                    "--require-source-sink-side-marker",
                    "--allow-source-sink-offset-short-trim",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(candidates) if row["selected"] == "1"]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["side"], "right")
            self.assertEqual(selected[0]["trim_bases"], "2")
            self.assertEqual(selected[0]["source_sink_side_bases_offset"], "1")
            self.assertEqual(selected[0]["effective_trim_bases"], "3")
            fasta = out.read_text()
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=right|trim=2\n", fasta)
            self.assertIn(">terminal_zero_support_trim|source=source|side=right|trim=3\nCATGATGC\n", fasta)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["emit_source_sink_side_bases_offset"], "1")
            self.assertEqual(summary_row["require_source_sink_side_marker"], "1")
            self.assertEqual(summary_row["allow_source_sink_offset_short_trim"], "1")

    def test_skip_other_contained_trims_suppresses_redundant_append(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_suffix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CATGATGCCCC\n"
                ">carrier\n"
                "TTCATGATGCAA\n"
            )
            reads.write_text("@r1\nCATGATG\n+\nIIIIIII\n@r2\nCATGATG\n+\nIIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "3",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--emit-source-sink-side-bases-offset",
                    "--require-source-sink-side-marker",
                    "--allow-source-sink-offset-short-trim",
                    "--skip-other-contained-trims",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(candidates) if row["selected"] == "1"]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["effective_trim_contained_in_other_record"], "1")
            self.assertEqual(selected[0]["effective_trim_best_other_kmer_fraction"], "1")
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=right|trim=3\n", out.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "0")
            self.assertEqual(summary_row["skipped_other_contained_records"], "1")
            self.assertEqual(summary_row["skip_other_contained_trims"], "1")

    def test_source_sink_contained_skip_preset_enables_safe_flags(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_suffix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CATGATGCCCC\n"
                ">carrier\n"
                "TTCATGATGCAA\n"
            )
            reads.write_text("@r1\nCATGATG\n+\nIIIIIII\n@r2\nCATGATG\n+\nIIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "3",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--selection-preset",
                    "source-sink-contained-skip",
                ],
                check=True,
            )

            self.assertNotIn(">terminal_zero_support_trim|source=source|side=right|trim=3\n", out.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_preset"], "source-sink-contained-skip")
            self.assertEqual(summary_row["emit_source_sink_side_bases_offset"], "1")
            self.assertEqual(summary_row["require_source_sink_side_marker"], "1")
            self.assertEqual(summary_row["allow_source_sink_offset_short_trim"], "1")
            self.assertEqual(summary_row["skip_other_contained_trims"], "1")
            self.assertEqual(summary_row["skipped_other_contained_records"], "1")

    def test_source_sink_contained_reject_preset_rejects_redundant_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_suffix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CATGATGCCCC\n"
                ">carrier\n"
                "TTCATGATGCAA\n"
            )
            reads.write_text("@r1\nCATGATG\n+\nIIIIIII\n@r2\nCATGATG\n+\nIIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "3",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--selection-preset",
                    "source-sink-contained-reject",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(candidates) if row["selected"] == "1"]
            self.assertEqual(selected, [])
            rejected = [
                row
                for row in read_tsv(candidates)
                if row["reason"] == "other_contained_effective_trim"
            ]
            self.assertEqual(len(rejected), 1)
            self.assertEqual(rejected[0]["effective_trim_contained_in_other_record"], "1")
            self.assertEqual(rejected[0]["effective_trim_best_other_kmer_fraction"], "1")
            self.assertNotIn(">terminal_zero_support_trim|source=source|side=right|trim=3\n", out.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_preset"], "source-sink-contained-reject")
            self.assertEqual(summary_row["appended_records"], "0")
            self.assertEqual(summary_row["skipped_other_contained_records"], "0")
            self.assertEqual(summary_row["skip_other_contained_trims"], "0")
            self.assertEqual(summary_row["reject_other_contained_effective_trim"], "1")

    def test_jaccard90_preset_relaxes_best_other_threshold(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_prefix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CCCCATGATG\n"
                ">near\n"
                "CATGATG\n"
            )
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--selection-preset",
                    "source-sink-contained-skip-jaccard90",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_preset"], "source-sink-contained-skip-jaccard90")
            self.assertEqual(summary_row["emit_source_sink_side_bases_offset"], "1")
            self.assertEqual(summary_row["require_source_sink_side_marker"], "1")
            self.assertEqual(summary_row["allow_source_sink_offset_short_trim"], "1")
            self.assertEqual(summary_row["skip_other_contained_trims"], "1")
            self.assertEqual(summary_row["min_best_other_jaccard"], "0.9")

    def test_min_effective_trim_length_rejects_short_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_suffix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CATGATGCCCC\n"
                ">near\n"
                "CATGATG\n"
            )
            reads.write_text("@r1\nCATGATG\n+\nIIIIIII\n@r2\nCATGATG\n+\nIIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "3",
                    "--min-best-other-jaccard",
                    "0.1",
                    "--emit-source-sink-side-bases-offset",
                    "--require-source-sink-side-marker",
                    "--allow-source-sink-offset-short-trim",
                    "--min-effective-trim-length",
                    "9",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(candidates) if row["selected"] == "1"]
            self.assertEqual(selected, [])
            candidate_rows = read_tsv(candidates)
            self.assertIn("short_effective_trim", {row["reason"] for row in candidate_rows})
            rejected = [row for row in candidate_rows if row["reason"] == "short_effective_trim"][0]
            self.assertEqual(rejected["effective_trim_length"], "8")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "0")
            self.assertEqual(summary_row["min_effective_trim_length"], "9")

    def test_jaccard90_long1800_preset_sets_length_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_prefix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CCCCATGATG\n"
                ">near\n"
                "CATGATG\n"
            )
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--selection-preset",
                    "source-sink-contained-skip-jaccard90-long1800",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_preset"], "source-sink-contained-skip-jaccard90-long1800")
            self.assertEqual(summary_row["min_best_other_jaccard"], "0.9")
            self.assertEqual(summary_row["min_effective_trim_length"], "1800")

    def test_jaccard80_long1200_preset_sets_relaxed_length_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "out.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">source path=source_sink_selected_tail_prefix:candidate=1,bases=1,min_bridge=4|u1,u2\n"
                "CCCCATGATG\n"
                ">near\n"
                "CATGATG\n"
            )
            reads.write_text("@r1\nATGATG\n+\nIIIIII\n@r2\nATGATG\n+\nIIIIII\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(out),
                    "--candidates-out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--k",
                    "3",
                    "--min-trim-bases",
                    "1",
                    "--selection-preset",
                    "source-sink-contained-skip-jaccard80-long1200",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_preset"], "source-sink-contained-skip-jaccard80-long1200")
            self.assertEqual(summary_row["min_best_other_jaccard"], "0.8")
            self.assertEqual(summary_row["min_effective_trim_length"], "1200")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
