#!/usr/bin/env python3
"""Tests for summarize_public_operating_points.py."""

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
    from .test_summarize_public_panel import assert_output_conflicts, assert_report_paths
else:
    from test_summarize_public_panel import assert_output_conflicts, assert_report_paths


SCRIPT = Path(__file__).with_name("summarize_public_operating_points.py")


class SummarizePublicOperatingPointsTest(unittest.TestCase):
    def test_invalid_headers_and_limits_leave_output_untouched(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "public.tsv"
            write_tsv(
                summary,
                [
                    public_row("A", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"),
                    public_row("B", "mintx", "winner", "9", "90", "500", "0.6", "2"),
                ],
            )
            later = root / "later.tsv"
            later.write_text("dataset\ttool\n")
            short = root / "short.tsv"
            short.write_text("tool\tdataset\nrnaspades\n")
            repeated = root / "repeated.tsv"
            repeated.write_text("tool\tdataset\ttool\n", encoding="utf-8-sig")
            duplicate = root / "duplicate.tsv"
            duplicate.write_text(
                "tool\tstatus\tseconds\tseconds\tpeak_rss_bytes\t"
                "remap_overall_alignment_rate\tremap_per_assembly_mbase\n"
                "rnaspades\tok\t10\t10\t100\t0.5\t1\n"
                "mintx\tok\t12\t9\t90\t0.6\t2\n"
            )
            for args, diagnostics in [
                (
                    ["--summary", summary, "--group-column", "datset", "--require-all-core-win"],
                    (summary.name, "--group-column", "missing", "datset"),
                ),
                (
                    [
                        "--summary", summary, "--summary", later,
                        "--group-column", "dataset", "--group-column", "accession",
                    ],
                    (later.name, "--group-column", "missing", "accession"),
                ),
                (
                    ["--summary", summary, "--summary", repeated],
                    (repeated.name, "duplicate header", "tool"),
                ),
                (
                    ["--summary", short, "--group-column", "dataset"],
                    (f"{short.name}:2", "missing", "dataset"),
                ),
                (
                    ["--summary", duplicate, "--require-all-core-win"],
                    (duplicate.name, "duplicate header", "seconds"),
                ),
                (
                    ["--summary", summary, "--top-per-group", "-1"],
                    ("--top-per-group", "non-negative"),
                ),
            ]:
                with self.subTest(args=args):
                    out = root / "deltas.tsv"
                    out.write_bytes(b"previous report\n")
                    result = run_cli(out, *args)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(out.read_bytes(), b"previous report\n")
                    self.assertNotIn("Traceback", result.stderr)
                    for message in diagnostics:
                        self.assertIn(message, result.stderr)

    def test_malformed_later_summary_fails_before_filtering_or_writing(self) -> None:
        long_name = "x" * 256
        cases = [
            ("", 1, "missing header"),
            ("\n", 1, "missing header"),
            ("tool\t\n", 1, "blank header"),
            ("tool\t  \n", 1, "blank header"),
            (f"tool\t{long_name}\t{long_name}\n", 1, "duplicate header"),
            ("tool_label\tstatus\nother\tok\n", 1, "missing required 'tool' column"),
            ('"tool"x\tstatus\n', 1, "invalid TSV"),
            ('tool\tstatus\n"win"ner\tok\n', 2, "invalid TSV"),
            ('tool\tnote\nother\t"unfinished\n', 2, "invalid TSV"),
            ("tool\tstatus\nmintx\tok\textra\n", 2, "extra cells"),
            ('tool\tnote\nother\t"two\nlines"\n\nother\tok\t\n', 5, "extra cells"),
            ("tool\tstatus\n\tfailed\textra\n", 2, "extra cells"),
            ("tool\tstatus\tnote\nother\tok\n", 2, "short row"),
            ("tool\tstatus\tnote\nmintx\tfailed\n", 2, "short row"),
            ('tool\tstatus\n""\n', 2, "short row"),
            ("tool\tstatus\tdataset\n\tfailed\n", 2, "missing value for group column 'dataset'"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, later = root / "first.tsv", root / "later.tsv"
            first.write_text("tool\tstatus\nrnaspades\tok\nmintx\tok\n")
            for data, line, reason in cases:
                later.write_text(data)
                for existing in (True, False):
                    with self.subTest(data=data, existing=existing):
                        out = root / "report.tsv" if existing else root / "new" / "report.tsv"
                        if existing:
                            out.write_bytes(b"previous report\n")
                        result = run_cli(
                            out, "--summary", first, "--summary", later, "--candidate-tool", "mintx"
                        )
                        self.assertEqual(result.returncode, 1, result.stderr)
                        self.assertEqual(result.stdout, "")
                        self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                        self.assertIn(f"{later}:{line}:", result.stderr)
                        self.assertIn(reason, result.stderr)
                        self.assertNotIn(long_name, result.stderr)
                        if existing:
                            self.assertEqual(out.read_bytes(), b"previous report\n")
                        else:
                            self.assertFalse(out.parent.exists())

    def test_input_underscore_tool_label_cannot_hide_loss(self) -> None:
        baseline = public_row("A", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1")
        winner = public_row("A", "mintx", "winner", "9", "90", "500", "0.6", "2")
        loser = public_row("A", "other", "loser", "12", "90", "500", "0.6", "2")
        winner["_tool_label"] = loser["_tool_label"] = "shared"
        duplicate = dict(winner, _tool_label="different", seconds_mean="8")
        result, report = run_summary_cli(
            [baseline, winner, loser, duplicate], "--require-all-core-win"
        )
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("A loser ", result.stderr)
        self.assertEqual(
            [(row["tool_label"], row["seconds_mean"], row["all_core_win"]) for row in report],
            [("winner", "9", "true"), ("loser", "12", "false")],
        )

    def test_underscore_tool_label_groups_without_overriding_variant_labels(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "input.tsv", Path(tmp) / "report.tsv"
            summary.write_text(
                "tool\ttool_variant\t_tool_label\tstatus\tseconds\n"
                "\n"
                'rnaspades\tdefault\t"one\ttwo\nthree"\tok\t10\n'
                'mintx\tfast\t"one\ttwo\nthree"\tok\t9\n'
                "\tignored\tother\tok\t1\n"
                "rnaspades\t\tother\tok\t20\n"
                "mintx\tfast\tother\tok\t\n",
                encoding="utf-8-sig",
            )
            result = run_cli(out, "--summary", summary, "--group-column", "_tool_label")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                [
                    (
                        r["tool_label"], r["baseline_label"],
                        r["seconds_mean"], r["baseline_seconds_mean"],
                    )
                    for r in read_tsv(out)
                ],
                [("mintx:fast", "rnaspades", "9", "10"), ("mintx:fast", "rnaspades", "", "20")],
            )

    def test_quoted_tabs_cannot_pair_unrelated_rows(self) -> None:
        baseline = public_row(
            "project\tone", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"
        )
        baseline["accession"] = "run"
        candidate = public_row("project", "mintx", "winner", "9", "90", "500", "0.6", "2")
        candidate["accession"] = "one\trun"
        result, report = run_summary_cli(
            [baseline, candidate], "--include-baseline", "--require-all-core-win"
        )
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("no public operating-point candidate rows were emitted", result.stderr)
        self.assertEqual([row["tool_label"] for row in report], ["rnaspades"])

    def test_explicit_group_values_are_preserved_before_adding_provenance(self) -> None:
        baseline = public_row("A", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1")
        candidate = public_row("A", "mintx", "winner", "9", "90", "500", "0.6", "2")
        baseline["_source_path"] = "first"
        candidate["_source_path"] = "second"
        result, report = run_summary_cli(
            [baseline, candidate], "--group-column", "_source_path", "--require-all-core-win"
        )
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("no public operating-point candidate rows were emitted", result.stderr)
        self.assertEqual(report, [])

    def test_quoted_groups_keep_separate_baselines_and_limits(self) -> None:
        rows = []
        for dataset, accession, seconds in [
            ("project\tone", 'run\n"two"', "10"),
            ("project", 'one\trun\n"two"', "20"),
        ]:
            for row in [
                public_row(dataset, "rnaspades", "rnaspades", seconds, "100", "500", "0.5", "1"),
                public_row(dataset, "mintx", "winner", "9", "90", "500", "0.6", "2"),
                public_row(dataset, "mintx", "loss", "30", "90", "500", "0.6", "2"),
            ]:
                row["accession"] = accession
                rows.append(row)
        report = run_summary(
            rows,
            "--group-column", "dataset",
            "--group-column", "accession",
            "--top-per-group", "1",
            "--require-all-core-win",
        )
        self.assertEqual(
            [
                (r["dataset"], r["accession"], r["tool_label"], r["baseline_seconds_mean"])
                for r in report
            ],
            [
                ("project", 'one\trun\n"two"', "winner", "20"),
                ("project\tone", 'run\n"two"', "winner", "10"),
            ],
        )

    def test_bom_and_heterogeneous_defaults_keep_repeated_labels(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "z.tsv", root / "a.tsv"
            out = root / "deltas.tsv"
            header = (
                "tool\tdataset\tstatus\tseconds\tpeak_rss_bytes\t"
                "remap_overall_alignment_rate\tremap_per_assembly_mbase"
            )
            first.write_text(
                f"{header}\n"
                "rnaspades\tA\tok\t10\t100\t0.5\t1\n"
                "mintx\tA\tok\t9\t90\t0.6\t2\n",
                encoding="utf-8-sig",
            )
            second.write_text(
                f"{header}\tseed\n"
                "mintx\tA\tok\t12\t90\t0.6\t2\t\n"
                "other\tA\tok\t12\t90\t0.6\t2\t42\n"
            )
            result = run_cli(
                out,
                "--summary", first,
                "--summary", second,
                "--top-per-group", "0",
                "--require-all-core-win",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            report = read_tsv(out)
            self.assertEqual(len(report), 1)
            self.assertEqual(report[0]["seconds_mean"], "9")
            self.assertEqual(report[0]["source_paths"], f"{second},{first}")

    def test_output_cannot_overwrite_repeated_summaries(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "first.tsv", root / "second.tsv"
            first.write_bytes(b"tool\nrnaspades\n")
            second.write_bytes(b"tool\ndemo\n")
            assert_output_conflicts(
                self, SCRIPT, [first, second], ["--summary", first, "--summary", second]
            )

    def test_input_errors_preserve_existing_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "report.tsv"
            out.write_bytes(b"previous report\n")
            fifo, link = root / "fifo", root / "link"
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            invalid, oversized = root / "invalid.tsv", root / "large.tsv"
            invalid.write_bytes(b"tool\ndemo\n\xff\n")
            oversized.write_bytes(b"tool\ndemo\n" + b"x" * (csv.field_size_limit() + 1))
            for path, reason in [
                (fifo, "regular file"),
                (link, "regular file"),
                (root, "regular file"),
                (root / "missing.tsv", os.strerror(errno.ENOENT)),
                (invalid, "invalid UTF-8"),
                (oversized, "invalid TSV"),
            ]:
                with self.subTest(path=path):
                    result = run_cli(out, "--summary", path)
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stdout, "")
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertIn(f"{path}:", result.stderr)
                    self.assertIn(reason, result.stderr)
                    self.assertEqual(out.read_bytes(), b"previous report\n")

    def test_report_paths_with_linked_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            (root / "data.tsv").write_bytes(b"tool\tstatus\nrnaspades\tok\ndemo\tok\n")
            summary.symlink_to(root / "data.tsv")
            assert_report_paths(self, root, lambda out: run_cli(out, "--summary", summary))

    def test_pairs_candidates_against_dataset_baseline(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "public.tsv"
            write_tsv(
                summary,
                [
                    public_row(
                        "DRR016127",
                        "rnaspades",
                        "rnaspades",
                        "4.153",
                        "188066474.667",
                        "439028",
                    "0.5603",
                    "1.27622839546",
                    remap_bowtie2="/env/base/bowtie2",
                ),
                public_row(
                    "DRR016127",
                    "mintx_adaptive",
                        "mintx_adaptive:d16_aggressive",
                        "4.11933333333",
                        "180352341.333",
                        "440458",
                    "0.5640",
                    "1.28048531302",
                    path_preset="d16-density-aggressive",
                    near_identity="0.9",
                    near_filtered="1",
                    noncompatible_pair_support="2",
                    noncompatible_pair_below="60",
                    noncompatible_pair_reciprocal="true",
                    noncompatible_pair_dominance="0.25",
                    candidate_score_margin="4",
                    noncompatible_solid_junction_kmers="2",
                    noncompatible_solid_junction_below="60",
                    solid_junction_kmers="3",
                    solid_junction_fraction="1",
                    remap_bowtie2="/env/candidate/bowtie2",
                ),
                ],
            )
            out = root / "deltas.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--require-all-core-win",
                ],
                check=True,
                timeout=5,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["dataset"], "DRR016127")
            self.assertEqual(row["baseline_label"], "rnaspades")
            self.assertEqual(row["all_core_win"], "true")
            self.assertEqual(row["core_win_count"], "4")
            self.assertEqual(row["remap_delta_vs_baseline"], "0.0037")
            self.assertEqual(row["report_adaptive_path_compact_preset"], "d16-density-aggressive")
            self.assertEqual(row["report_path_near_contained_identity_mean"], "0.9")
            self.assertEqual(row["report_path_near_contained_filtered_records_mean"], "1")
            self.assertEqual(
                row["report_path_approx_overlap_compact_noncompatible_min_pair_support_mean"],
                "2",
            )
            self.assertEqual(
                row[
                    "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap_mean"
                ],
                "60",
            )
            self.assertEqual(
                row["report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best"],
                "true",
            )
            self.assertEqual(
                row["report_path_approx_overlap_compact_noncompatible_min_pair_dominance_mean"],
                "0.25",
            )
            self.assertEqual(
                row["report_path_approx_overlap_compact_min_candidate_score_margin_mean"],
                "4",
            )
            self.assertEqual(
                row[
                    "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers_mean"
                ],
                "2",
            )
            self.assertEqual(
                row[
                    "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap_mean"
                ],
                "60",
            )
            self.assertEqual(
                row["report_path_approx_overlap_compact_min_solid_junction_kmers_mean"],
                "3",
            )
            self.assertEqual(
                row["report_path_approx_overlap_compact_min_solid_junction_fraction_mean"],
                "1",
            )
            self.assertEqual(row["remap_bowtie2"], "/env/candidate/bowtie2")
            self.assertEqual(row["baseline_remap_bowtie2"], "/env/base/bowtie2")
            self.assertEqual(row["remap_bowtie2_build"], "/env/candidate/bowtie2-build")
            self.assertEqual(row["baseline_remap_bowtie2_build"], "/env/base/bowtie2-build")
            self.assertTrue(row["remap_index_command"].startswith("/env/candidate/bowtie2-build"))
            self.assertTrue(row["baseline_remap_index_command"].startswith("/env/base/bowtie2-build"))
            self.assertAlmostEqual(float(row["speedup_vs_baseline"]), 1.00817, places=5)

    def test_explicit_status_overrides_aggregates_for_baselines_and_candidates(self) -> None:
        runs = {"ok_runs": "3", "runs": "3"}
        counts = {"failed_runs": "0", "missing_runs": "0"}
        report = run_summary(
            [
                dict(dataset="A", tool="rnaspades", status="failed", seconds="10", **runs),
                dict(dataset="A", tool="unpaired", status="ok", seconds="5"),
                dict(dataset="B", tool="rnaspades", status="", statuses="ok:3", seconds="20", **counts),
                dict(dataset="B", tool="missing", status="missing", seconds="1", **runs),
                dict(dataset="B", tool="failed", status="failed", statuses="ok", seconds="2"),
                dict(dataset="B", tool="uppercase", status="OK", seconds="3", **counts),
                dict(dataset="B", tool="valid", status="available", statuses="failed", seconds="5"),
                dict(dataset="B", tool="aggregate", status="", seconds="10", **runs),
            ],
            "--include-baseline",
        )
        self.assertEqual(
            [(r["dataset"], r["tool"], r["speedup_vs_baseline"]) for r in report],
            [("B", "aggregate", "2"), ("B", "valid", "4"), ("B", "rnaspades", "1")],
        )

    def test_component_point_can_win_resources_without_density(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "public.tsv"
            write_tsv(
                summary,
                [
                    public_row(
                        "DRR001237",
                        "rnaspades",
                        "rnaspades",
                        "2.07033333333",
                        "146987690.667",
                        "20968",
                        "0.0824",
                        "3.9297977871",
                    ),
                    public_row(
                        "DRR001237",
                        "mintx_adaptive",
                        "mintx_adaptive:component_density",
                        "0.707666666667",
                        "19462826.6667",
                        "27458",
                        "0.0826",
                        "3.00823075242",
                        component_preset="d001237-density",
                    ),
                ],
            )
            out = root / "deltas.tsv"

            subprocess.run(
                [sys.executable, str(SCRIPT), "--summary", str(summary), "--out", str(out)],
                check=True,
                timeout=5,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["remap_ge_baseline"], "true")
            self.assertEqual(row["remap_density_ge_baseline"], "false")
            self.assertEqual(row["faster_than_baseline"], "true")
            self.assertEqual(row["lower_rss_than_baseline"], "true")
            self.assertEqual(row["all_core_win"], "false")
            self.assertEqual(row["core_win_count"], "3")
            self.assertEqual(row["report_adaptive_component_compact_preset"], "d001237-density")

    def test_require_all_core_win_fails_on_density_loss(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "public.tsv"
            write_tsv(
                summary,
                [
                    public_row(
                        "DRR001237",
                        "rnaspades",
                        "rnaspades",
                        "2.07033333333",
                        "146987690.667",
                        "20968",
                        "0.0824",
                        "3.9297977871",
                    ),
                    public_row(
                        "DRR001237",
                        "mintx_adaptive",
                        "mintx_adaptive:component_density",
                        "0.707666666667",
                        "19462826.6667",
                        "27458",
                        "0.0826",
                        "3.00823075242",
                    ),
                ],
            )
            out = root / "deltas.tsv"

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--require-all-core-win",
                ],
                check=False,
                capture_output=True,
                text=True,
                timeout=5,
            )

            self.assertEqual(result.returncode, 1)
            self.assertTrue(out.exists())
            self.assertIn("not an all-core win", result.stderr)
            self.assertIn("mintx_adaptive:component_density", result.stderr)
            self.assertIn("remap_density_ge_baseline=false", result.stderr)

    def test_flags_use_unrounded_values_at_epsilon_bounds(self) -> None:
        baseline = public_row("D", "ref", "ref", "1", "1", "1", "0", "0")
        limit = "1.000000000001"
        at_limit = public_row("D", "test", "equal", limit, limit, limit, "-1e-12", "-1e-12")
        args = ("--baseline-label", "ref", "--require-all-core-win")
        [equal] = run_summary([baseline, at_limit], *args)
        self.assertEqual(equal["core_win_count"], "4")
        self.assertEqual(equal["smaller_assembly_than_baseline"], "true")

        ratio = "1.000000000003"
        delta = "-1.000000000003e-12"
        for metric, value, field, flag in [
            ("seconds", ratio, "seconds_ratio_to_baseline", "faster_than_baseline"),
            ("peak_rss_bytes", ratio, "peak_rss_ratio_to_baseline", "lower_rss_than_baseline"),
            (
                "assembly_bases", ratio, "assembly_bases_ratio_to_baseline",
                "smaller_assembly_than_baseline",
            ),
            (
                "remap_overall_alignment_rate", delta, "remap_delta_vs_baseline",
                "remap_ge_baseline",
            ),
            (
                "remap_per_assembly_mbase", delta, "remap_per_assembly_mbase_delta_vs_baseline",
                "remap_density_ge_baseline",
            ),
        ]:
            with self.subTest(metric=metric):
                candidate = public_row("D", "test", "outside", "1", "1", "1", "0", "0")
                candidate[metric] = value
                result, report = run_summary_cli([baseline, candidate], *args)
                [row] = report
                self.assertEqual(row[field], "1" if value == ratio else "-1e-12")
                self.assertEqual(row[field], equal[field])
                self.assertEqual(row[flag], "false")
                core = metric != "assembly_bases"
                self.assertEqual(row["core_win_count"], "3" if core else "4")
                self.assertEqual(row["all_core_win"], "false" if core else "true")
                self.assertEqual(result.returncode, 1 if core else 0, result.stderr)

    def test_overflow_is_missing_for_each_derived_field(self) -> None:
        large, small = "1e250", "1e-250"
        result, report = run_summary_cli(
            [
                public_row("D", "ref", "ref", small, small, small, "-1e308", "-1e308"),
                public_row("D", "test", "overflow", large, "-1e250", large, "1e308", "1e308"),
                public_row("D", "test", "z_finite", "1", "1", "1", "-1.1e308", "-1.1e308"),
                public_row("R", "ref", "ref", large, "1", "1", small, small),
                public_row("R", "test", "reverse", small, "1", "1", large, large),
            ],
            "--baseline-label", "ref", "--require-all-core-win",
        )
        self.assertEqual(result.returncode, 1, result.stderr)
        finite, overflow, reverse = report
        self.assertEqual(finite["tool_label"], "z_finite")
        self.assertEqual(finite["core_win_count"], "0")
        for field in [
            "seconds_ratio_to_baseline", "peak_rss_ratio_to_baseline", "rss_reduction_fraction",
            "assembly_bases_ratio_to_baseline", "assembly_nonredundant_bases_ratio_to_baseline",
            "remap_delta_vs_baseline", "remap_per_assembly_mbase_delta_vs_baseline",
            "remap_per_nonredundant_mbase_delta_vs_baseline",
            "faster_than_baseline", "lower_rss_than_baseline", "smaller_assembly_than_baseline",
            "remap_ge_baseline", "remap_density_ge_baseline",
        ]:
            self.assertEqual(overflow[field], "", field)
        self.assertEqual(overflow["core_win_count"], "0")
        self.assertEqual(overflow["all_core_win"], "false")
        self.assertEqual(overflow["remap_ratio_to_baseline"], "-1")
        for field in [
            "speedup_vs_baseline", "remap_ratio_to_baseline",
            "remap_per_assembly_mbase_ratio_to_baseline",
            "remap_per_nonredundant_mbase_ratio_to_baseline",
        ]:
            self.assertEqual(reverse[field], "", field)
        self.assertEqual(reverse["seconds_ratio_to_baseline"], "0")
        self.assertEqual(reverse["all_core_win"], "true")

    def test_included_baseline_alone_cannot_satisfy_gate(self) -> None:
        baseline = public_row("D", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1")
        winner = public_row("D", "mintx", "winner", "9", "90", "500", "0.6", "2")
        for rows, args in [
            ([baseline], []),
            ([baseline, winner], ["--candidate-tool", "other"]),
        ]:
            with self.subTest(args=args):
                result, report = run_summary_cli(
                    rows, "--include-baseline", "--require-all-core-win", *args
                )
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("no public operating-point candidate rows were emitted", result.stderr)
                self.assertEqual([row["tool_label"] for row in report], ["rnaspades"])

    def test_included_baseline_cannot_displace_losing_candidate(self) -> None:
        result, report = run_summary_cli(
            [
                public_row("D", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"),
                public_row("D", "mintx", "loss", "9", "90", "500", "0.6", "0.9"),
            ],
            "--include-baseline",
            "--top-per-group", "1",
            "--require-all-core-win",
        )
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("D loss", result.stderr)
        self.assertIn("remap_density_ge_baseline=false", result.stderr)
        self.assertCountEqual(
            [(row["tool_label"], row["core_win_count"]) for row in report],
            [("loss", "3"), ("rnaspades", "4")],
        )

    def test_included_baseline_is_extra_even_when_tied_with_winner(self) -> None:
        report = run_summary(
            [
                public_row("D", "ref", "ref:first", "10", "100", "500", "0.5", "1"),
                public_row("D", "ref", "ref:other", "8", "80", "500", "0.7", "2"),
                public_row("D", "mintx", "winner", "9", "90", "500", "0.5", "1"),
            ],
            "--baseline-label", "ref",
            "--include-baseline",
            "--top-per-group", "1",
            "--require-all-core-win",
        )
        self.assertCountEqual(
            [(row["tool_label"], row["baseline_label"]) for row in report],
            [("winner", "ref:first"), ("ref:first", "ref:first")],
        )

    def test_filter_and_top_apply_only_to_candidates_across_groups(self) -> None:
        report = run_summary(
            [
                public_row("A", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"),
                public_row("A", "other", "excluded", "9", "90", "500", "0.7", "3"),
                public_row("A", "mintx", "loss", "11", "90", "500", "0.5", "1"),
                public_row("A", "mintx", "winner", "9", "90", "500", "0.6", "2"),
                public_row("B", "rnaspades", "rnaspades", "10", "100", "500", "0.5", ""),
                public_row("B", "other", "excluded", "9", "90", "500", "0.7", "3"),
                public_row("C", "mintx", "unmatched", "9", "90", "500", "0.6", "2"),
            ],
            "--include-baseline",
            "--candidate-tool", "mintx",
            "--top-per-group", "1",
            "--require-all-core-win",
        )
        self.assertCountEqual(
            [(row["dataset"], row["tool_label"], row["all_core_win"]) for row in report],
            [("A", "winner", "true"), ("A", "rnaspades", "true"), ("B", "rnaspades", "false")],
        )

    def test_top_per_group_keeps_best_candidate_after_duplicate_baseline(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary_a = root / "public-a.tsv"
            summary_b = root / "public-b.tsv"
            baseline = public_row(
                "DRR067136",
                "rnaspades",
                "rnaspades",
                "4.80533333333",
                "182778538.667",
                "317148",
                "0.2763",
                "0.871202088615",
            )
            write_tsv(summary_a, [baseline])
            write_tsv(
                summary_b,
                [
                    baseline,
                    public_row(
                        "DRR067136",
                        "mintx_adaptive",
                        "mintx_adaptive:compact_readcover317",
                        "4.25533333333",
                        "170000000",
                        "317200",
                        "0.2764",
                        "0.8715",
                    ),
                    public_row(
                        "DRR067136",
                        "mintx_adaptive",
                        "mintx_adaptive:d067136_density",
                        "4.345",
                        "168067072",
                        "284964",
                        "0.2765",
                        "0.970298002555",
                        path_preset="d067136-density",
                    ),
                ],
            )
            out = root / "deltas.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary_a),
                    "--summary",
                    str(summary_b),
                    "--out",
                    str(out),
                    "--top-per-group",
                    "1",
                ],
                check=True,
                timeout=5,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["tool_label"], "mintx_adaptive:d067136_density")
            self.assertEqual(rows[0]["all_core_win"], "true")

    def test_top_per_group_prefers_zero_to_negative_deltas(self) -> None:
        # Faster candidates trade one metric win for speed, keeping three core wins.
        rows = [
            public_row("remap", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"),
            public_row("remap", "mintx", "a_loss", "9", "90", "500", "0.4", "1"),
            public_row("remap", "mintx", "z_match", "11", "90", "500", "0.5", "1"),
            public_row("density", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"),
            public_row("density", "mintx", "a_loss", "9", "90", "500", "0.6", "0.9"),
            public_row("density", "mintx", "z_match", "11", "90", "500", "0.5", "1"),
        ]
        for row in rows:
            row["dataset"] = "panel"

        selected = run_summary(rows, "--top-per-group", "1")
        self.assertEqual(
            [(row["accession"], row["tool_label"]) for row in selected],
            [("density", "z_match"), ("remap", "z_match")],
        )

    def test_full_and_top_order_use_unrounded_deltas(self) -> None:
        for metric, field in [
            ("remap_per_assembly_mbase", "remap_per_assembly_mbase_delta_vs_baseline"),
            ("remap_overall_alignment_rate", "remap_delta_vs_baseline"),
        ]:
            with self.subTest(metric=metric):
                rows = [public_row("D", "ref", "ref", "1", "1", "1", "0", "0")]
                for label, value in [("a", "0.1234567890123"), ("z", "0.1234567890124")]:
                    candidate = public_row("D", "test", label, "1", "1", "1", "0", "0")
                    candidate[metric] = value
                    rows.append(candidate)
                args = ("--baseline-label", "ref", "--require-all-core-win")
                full = run_summary(rows, *args)
                self.assertEqual([row[field] for row in full], ["0.123456789012"] * 2)
                self.assertEqual([row["tool_label"] for row in full], ["z", "a"])
                top = run_summary(rows, *args, "--top-per-group", "1")
                self.assertEqual([row["tool_label"] for row in top], ["z"])

                # Separate groups with the same dataset and accession need the global sort.
                baseline, a, z = rows
                separate = [
                    dict(baseline, group="1"), dict(a, group="1"),
                    dict(baseline, group="2"), dict(z, group="2"),
                ]
                full = run_summary(separate, *args, "--group-column", "group")
                self.assertEqual([row["tool_label"] for row in full], ["z", "a"])

    def test_full_output_breaks_core_ties_by_density_then_remap_then_label(self) -> None:
        rows = run_summary(
            [
                public_row("D", "rnaspades", "rnaspades", "10", "100", "500", "0.5", "1"),
                public_row("D", "mintx", "fewer_wins", "11", "110", "500", "0.9", "2"),
                public_row("D", "mintx", "blank_density", "9", "90", "500", "0.8", ""),
                public_row("D", "mintx", "density_loss", "9", "90", "500", "0.7", "0.9"),
                public_row("D", "mintx", "blank_remap", "9", "90", "500", "", "1"),
                public_row("D", "mintx", "infinite_remap", "9", "90", "500", "inf", "1"),
                public_row("D", "mintx", "remap_loss", "9", "90", "500", "0.4", "1"),
                public_row("D", "mintx", "match_b", "11", "90", "500", "0.5", "1"),
                public_row("D", "mintx", "match_a", "11", "90", "500", "0.5", "1"),
                public_row("D", "mintx", "remap_gain", "11", "90", "500", "0.6", "1"),
            ]
        )
        self.assertEqual(
            [
                (
                    row["tool_label"],
                    row["core_win_count"],
                    row["remap_per_assembly_mbase_delta_vs_baseline"],
                    row["remap_delta_vs_baseline"],
                )
                for row in rows
            ],
            [
                ("remap_gain", "3", "0", "0.1"),
                ("match_a", "3", "0", "0"),
                ("match_b", "3", "0", "0"),
                ("remap_loss", "3", "0", "-0.1"),
                ("blank_remap", "3", "0", ""),
                ("infinite_remap", "3", "0", ""),
                ("density_loss", "3", "-0.1", "0.2"),
                ("blank_density", "3", "", "0.3"),
                ("fewer_wins", "2", "1", "0.4"),
            ],
        )


def run_summary(rows: list[dict[str, str]], *args: str) -> list[dict[str, str]]:
    result, report = run_summary_cli(rows, *args)
    result.check_returncode()
    return report


def run_summary_cli(
    rows: list[dict[str, str]], *args: str
) -> tuple[subprocess.CompletedProcess[str], list[dict[str, str]]]:
    with tempfile.TemporaryDirectory() as tmp:
        summary = Path(tmp) / "public.tsv"
        out = Path(tmp) / "deltas.tsv"
        write_tsv(summary, rows)
        result = run_cli(out, "--summary", summary, *args)
        return result, read_tsv(out)


def run_cli(out: Path, *args: str | Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, SCRIPT, "--out", out, *args],
        capture_output=True,
        text=True,
        timeout=5,
    )


def public_row(
    dataset: str,
    tool: str,
    label: str,
    seconds: str,
    rss: str,
    bases: str,
    remap: str,
    remap_mbase: str,
    *,
    path_preset: str = "",
    component_preset: str = "",
    near_identity: str = "",
    near_filtered: str = "",
    noncompatible_pair_support: str = "",
    noncompatible_pair_below: str = "",
    noncompatible_pair_reciprocal: str = "",
    noncompatible_pair_dominance: str = "",
    candidate_score_margin: str = "",
    noncompatible_solid_junction_kmers: str = "",
    noncompatible_solid_junction_below: str = "",
    solid_junction_kmers: str = "",
    solid_junction_fraction: str = "",
    remap_bowtie2: str = "",
) -> dict[str, str]:
    remap_bowtie2_build = remap_bowtie2.replace("bowtie2", "bowtie2-build") if remap_bowtie2 else ""
    return {
        "dataset": dataset,
        "accession": dataset,
        "tool": tool,
        "tool_label": label,
        "runs": "3",
        "ok_runs": "3",
        "seconds_mean": seconds,
        "peak_rss_bytes_mean": rss,
        "assembly_bases_mean": bases,
        "assembly_nonredundant_bases_mean": bases,
        "remap_overall_alignment_rate_mean": remap,
        "remap_per_assembly_mbase_mean": remap_mbase,
        "remap_per_nonredundant_mbase_mean": remap_mbase,
        "remap_bowtie2": remap_bowtie2,
        "remap_bowtie2_build": remap_bowtie2_build,
        "remap_index_command": f"{remap_bowtie2_build} assembly.fa index" if remap_bowtie2 else "",
        "remap_command": f"{remap_bowtie2} -x index -U reads.fq" if remap_bowtie2 else "",
        "report_adaptive_path_compact_preset": path_preset,
        "report_adaptive_component_compact_preset": component_preset,
        "report_path_near_contained_identity_mean": near_identity,
        "report_path_near_contained_filtered_records_mean": near_filtered,
        "report_path_approx_overlap_compact_noncompatible_min_pair_support_mean": (
            noncompatible_pair_support
        ),
        "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap_mean": (
            noncompatible_pair_below
        ),
        "report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best": (
            noncompatible_pair_reciprocal
        ),
        "report_path_approx_overlap_compact_noncompatible_min_pair_dominance_mean": (
            noncompatible_pair_dominance
        ),
        "report_path_approx_overlap_compact_min_candidate_score_margin_mean": (
            candidate_score_margin
        ),
        "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers_mean": (
            noncompatible_solid_junction_kmers
        ),
        "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap_mean": (
            noncompatible_solid_junction_below
        ),
        "report_path_approx_overlap_compact_min_solid_junction_kmers_mean": (
            solid_junction_kmers
        ),
        "report_path_approx_overlap_compact_min_solid_junction_fraction_mean": (
            solid_junction_fraction
        ),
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
