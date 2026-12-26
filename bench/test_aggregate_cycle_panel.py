import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import aggregate_cycle_panel as panel
else:
    import aggregate_cycle_panel as panel


SCRIPT = Path(__file__).with_name("aggregate_cycle_panel.py")


class AggregateCyclePanelTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.first = self._write_summary(self.root, "ds-a", seconds="2.0", rss="1000000")
        self.second = self._write_summary(self.root, "ds-b", seconds="4.0", rss="3000000")
        self.per_dataset = self.root / "per_dataset_comparison.tsv"
        self.aggregate = self.root / "aggregate_comparison.tsv"

    def _run(self, *args, datasets=("ds-a", "ds-b")):
        dataset_args = ["--datasets", *datasets] if datasets is not None else []
        return subprocess.run(
            [
                sys.executable, str(SCRIPT), "--outdir", self.root, "--cycle", "504",
                *dataset_args, *args,
            ],
            capture_output=True, text=True, timeout=5,
        )

    def _assert_rejected(self, *args, error, **kwargs):
        self.per_dataset.write_bytes(b"old per-dataset")
        self.aggregate.write_bytes(b"old aggregate")
        result = self._run(*args, **kwargs)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertNotIn("Traceback", result.stderr)
        self.assertIn(error, result.stderr)
        self.assertEqual(self.per_dataset.read_bytes(), b"old per-dataset")
        self.assertEqual(self.aggregate.read_bytes(), b"old aggregate")
        return result

    def test_writes_numbered_per_dataset_and_aggregate_tables(self):
        result = self._run()
        self.assertEqual(result.returncode, 0, result.stderr)

        per_dataset = self._read_rows(self.per_dataset)
        self.assertEqual(["ds-a", "ds-b"], [row["dataset"] for row in per_dataset])
        self.assertEqual("1.0", per_dataset[0]["peak_rss_mb"])
        self.assertEqual("3.0", per_dataset[1]["peak_rss_mb"])

        aggregate = self._read_rows(self.aggregate)
        self.assertEqual("Cycle504", aggregate[0]["cycle"])
        self.assertEqual("504", aggregate[0]["measured_cycle"])
        self.assertEqual("3.0", aggregate[0]["mean_seconds"])
        self.assertEqual("2.0", aggregate[0]["mean_peak_rss_mb"])
        self.assertEqual("0.33", aggregate[0]["mean_full_contained"])

    def test_rejects_repeated_summary_without_changing_reports(self):
        summary = Path("degraded/seed1/summary.tsv")
        symlink = self.root / "ds-link" / summary
        hardlink = self.root / "ds-hard" / summary
        symlink.parent.mkdir(parents=True)
        hardlink.parent.mkdir(parents=True)
        symlink.symlink_to(self.first)
        hardlink.hardlink_to(self.first)
        for label in ("ds-a", "ds-a/../ds-a", "ds-link", "ds-hard"):
            with self.subTest(label=label):
                alias = self.root / label / summary
                self._assert_rejected(
                    datasets=("ds-a", "ds-b", label),
                    error=f"duplicate summary: dataset 'ds-a' ({self.first}) and dataset {label!r} ({alias})",
                )

    def test_rejects_invalid_summary_names_without_changing_reports(self):
        for name in ("summary.tsv/", "summary.tsv/.", "", ".", "..", "nested/.."):
            with self.subTest(name=name):
                result = self._assert_rejected(
                    "--summary-name", name, error="argument --summary-name: expected a file path",
                )
                self.assertEqual(result.returncode, 2, result.stderr)

    def test_accepts_nested_summary_name(self):
        name = "nested/results.tsv"
        path = self.first.parent / name
        path.parent.mkdir()
        path.symlink_to(self.second)
        result = self._run("--summary-name", name, datasets=("ds-a",))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self._read_rows(self.aggregate)[0]["mean_seconds"], "4.0")

    def test_rejects_shared_absolute_summary_before_creating_reports(self):
        result = self._run("--summary-name", self.first)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertNotIn("Traceback", result.stderr)
        self.assertIn(
            f"duplicate summary: dataset 'ds-a' ({self.first}) and dataset 'ds-b' ({self.first})",
            result.stderr,
        )
        self.assertFalse(self.per_dataset.exists())
        self.assertFalse(self.aggregate.exists())

    def test_accepts_absolute_summary_for_one_dataset(self):
        result = self._run("--summary-name", self.first, datasets=("ds-b",))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self._read_rows(self.aggregate)[0]["mean_seconds"], "2.0")

    def test_accepts_identical_independent_files_in_requested_order(self):
        self.second.write_bytes(self.first.read_bytes())
        result = self._run(datasets=("ds-b", "ds-a"))
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self._read_rows(self.per_dataset)
        self.assertEqual([row["dataset"] for row in rows], ["ds-b", "ds-a"])
        self.assertEqual(self._read_rows(self.aggregate)[0]["mean_seconds"], "2.0")

    def test_default_datasets_use_first_rows_in_order(self):
        labels = [
            "ensembl-fungi-yeast", "ensembl-plants-arabidopsis", "gencode-human", "gencode-mouse",
        ]
        for index, label in enumerate(labels):
            path = self.root / label / "degraded" / "seed1" / "summary.tsv"
            path.parent.mkdir(parents=True)
            path.write_text(f"seconds\n{index}\n9\n")
        result = self._run(datasets=None)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self._read_rows(self.per_dataset)
        self.assertEqual([row["dataset"] for row in rows], labels)
        self.assertEqual(self._read_rows(self.aggregate)[0]["mean_seconds"], "1.5")

    def test_rejects_either_report_aliasing_a_summary(self):
        original = self.second.read_bytes()
        hardlink = self.root / "hardlink"
        hardlink.hardlink_to(self.second)
        symlink = self.root / "symlink"
        symlink.symlink_to(self.second)
        for flag in ("--per-dataset-out", "--aggregate-out"):
            for alias in (self.second, hardlink, symlink):
                with self.subTest(flag=flag, alias=alias):
                    self._assert_rejected(
                        flag, alias, error=f"{flag} {alias} conflicts with input file {self.second}",
                    )
                    self.assertEqual(self.second.read_bytes(), original)

    def test_rejects_aggregate_redirected_to_input_during_preparation(self):
        original = self.first.read_bytes()
        self.per_dataset.write_bytes(b"old per-dataset")
        self.aggregate.write_bytes(b"old aggregate")
        prepare = panel._prepare_tsv

        def redirect(flag, path, columns, rows):
            if path == self.aggregate:
                path.unlink()
                os.link(self.first, path)
            return prepare(flag, path, columns, rows)

        argv = [str(SCRIPT), "--outdir", str(self.root), "--cycle", "504", "--datasets", "ds-a"]
        with patch.object(sys, "argv", argv), patch.object(panel, "_prepare_tsv", redirect):
            with self.assertRaises(SystemExit) as error:
                panel.main()
        self.assertIn(
            f"--aggregate-out {self.aggregate}: destination changed", str(error.exception)
        )
        self.assertTrue(self.aggregate.samefile(self.first))
        self.assertEqual(self.first.read_bytes(), original)
        self.assertEqual(self.per_dataset.read_bytes(), b"old per-dataset")

    def test_protects_missing_custom_summary_before_reading(self):
        missing = self.root / "ds-b" / "custom" / "seed2" / "results.tsv"
        self._assert_rejected(
            "--scenario", "custom", "--seed", "seed2", "--summary-name", "results.tsv",
            "--aggregate-out", missing,
            error=f"--aggregate-out {missing} conflicts with input file {missing}",
        )
        self.assertFalse(missing.parent.exists())

    def test_rejects_identical_linked_and_nested_reports(self):
        parent = self.root / "new"
        child = parent / "nested" / "report.tsv"
        existing = self.root / "report.tsv"
        existing.write_bytes(b"original")
        alias = self.root / "alias"
        alias.hardlink_to(existing)
        for per, agg in (
            (parent, parent), (existing, alias), (parent, child), (child, parent),
            (parent, parent / ".." / "other.tsv"),
        ):
            with self.subTest(per=per, agg=agg):
                self._assert_rejected(
                    "--per-dataset-out", per, "--aggregate-out", agg,
                    error=f"--aggregate-out {agg} conflicts with --per-dataset-out {per}",
                )
                self.assertFalse(parent.exists())
                self.assertEqual(existing.read_bytes(), b"original")

    def test_rejects_blocked_and_nonregular_destinations(self):
        blocker = self.root / "file"
        blocker.write_bytes(b"keep")
        fifo = self.root / "pipe"
        os.mkfifo(fifo)
        link = self.root / "linked-pipe"
        link.symlink_to(fifo)
        for flag in ("--per-dataset-out", "--aggregate-out"):
            for target in (self.root, blocker / "new" / "report", fifo, link):
                with self.subTest(flag=flag, target=target):
                    self._assert_rejected(flag, target, error=f"{flag} {target}")
                    self.assertEqual(blocker.read_bytes(), b"keep")

    def test_second_open_failure_preserves_existing_and_absent_first_report(self):
        runs = self.root / "runs"
        agg = self.root / "agg"
        # resolve() drops the missing component, but open() still needs it.
        agg.symlink_to("missing/../target")
        for old in (None, b"", b"old runs"):
            with self.subTest(old=old):
                if old is not None:
                    runs.write_bytes(old)
                result = self._run("--per-dataset-out", runs, "--aggregate-out", agg)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                if old is None:
                    self.assertFalse(os.path.lexists(runs))
                else:
                    self.assertEqual(runs.read_bytes(), old)
                self.assertEqual(agg.readlink(), Path("missing/../target"))
                self.assertFalse((self.root / "target").exists())
                self.assertNotIn("Traceback", result.stderr)
                self.assertIn(f"--aggregate-out {agg}:", result.stderr)

    def test_unencodable_panel_preserves_both_reports(self):
        self._assert_rejected("--panel", b"\xff", error=f"--aggregate-out {self.aggregate}:")

    def test_linked_reports_keep_exact_utf8_tsv_bytes(self):
        self.first.write_bytes(b"seconds\n1.00\n")
        self.second.write_bytes(b"seconds\n7\n")
        runs = self.root / "runs"
        agg = self.root / "agg"
        runs.write_bytes(b"x" * 1024)
        agg.write_bytes(b"y" * 1024)
        self.per_dataset.symlink_to(runs)
        self.aggregate.hardlink_to(agg)
        result = self._run(
            "--panel", 'é\t"dummy"', "--tool", "T", "--preset", "P", datasets=("ds-b", "ds-a"),
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.per_dataset.readlink(), runs)
        self.assertTrue(self.aggregate.samefile(agg))

        blank_fields = "\t" * (len(panel.PER_DATASET_COLUMNS) - 2)
        header = "\t".join(panel.PER_DATASET_COLUMNS)
        expected_runs = (
            f"{header}\r\n"
            f"ds-b\t7{blank_fields}\r\n"
            f"ds-a\t1.00{blank_fields}\r\n"
        )
        means = "\t".join(f"mean_{column}" for column in panel.PER_DATASET_COLUMNS[1:])
        expected_agg = (
            f"cycle\tmeasured_cycle\tpanel\ttool\tpreset\t{means}\r\n"
            f'Cycle504\t504\t"é\t""dummy"""\tT\tP\t4.0{blank_fields}\r\n'
        )
        self.assertEqual(runs.read_bytes(), expected_runs.encode("utf-8"))
        self.assertEqual(agg.read_bytes(), expected_agg.encode("utf-8"))

    def test_write_tsv_keeps_column_order_and_missing_fields(self):
        path = self.root / "nested" / "table.tsv"
        panel.write_tsv(path, ["b", "a"], [{"a": 1, "b": "é\nx"}, {"b": "2.00"}])
        self.assertEqual(path.read_bytes(), 'b\ta\r\n"é\nx"\t1\r\n2.00\t\r\n'.encode("utf-8"))

    def test_validates_the_entire_summary_before_writing(self):
        for data, error in (
            (b"seconds\n\n", "empty summary"),
            (b"seconds\tseconds\n1\t2\n", "duplicate header 'seconds'"),
            (b"seconds\n1\n2\t3\n", "line 3: expected 1 columns, got 2"),
            (b"seconds\n\xff\n", "invalid UTF-8"),
        ):
            with self.subTest(error=error):
                self.second.write_bytes(data)
                self._assert_rejected(error=f"{self.second}: {error}")
        self.second.unlink()
        self._assert_rejected(error=f"{self.second}:")
        os.mkfifo(self.second)
        self._assert_rejected(error=f"{self.second}: not a regular file")

    def test_rejects_bad_metrics_with_source_path_and_column(self):
        for column, value in (
            ("seconds", "oops"), ("peak_rss_bytes", "NaN"),
            ("eval_path_full_recall", "-inf"), ("assembly_bases", "1e999"),
        ):
            with self.subTest(column=column, value=value):
                self.second.write_text(f"{column}\n{value}\n")
                self._assert_rejected(error=f"{self.second}: {column}")

    def test_nested_reports_use_first_row_and_preserve_optional_blanks(self):
        self.first.write_bytes(b'\xef\xbb\xbfseconds\tpeak_rss_bytes\n\n"2.00"\t\nignored\t1\n')
        self.second.write_bytes(b"seconds\tpeak_rss_bytes\n\t3000000\n")
        per = self.root / "new" / "details" / "report.tsv"
        agg = self.root / "new" / "totals" / "report.tsv"
        result = self._run("--per-dataset-out", per, "--aggregate-out", agg)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self._read_rows(per)
        self.assertEqual([row["seconds"] for row in rows], ["2.00", ""])
        self.assertEqual([row["peak_rss_mb"] for row in rows], ["", "3.0"])
        (summary,) = self._read_rows(agg)
        self.assertEqual(summary["mean_seconds"], "2.0")
        self.assertEqual(summary["mean_peak_rss_mb"], "3.0")
        self.assertEqual(summary["mean_full_contained"], "")

    def test_ordinary_means_keep_original_rounding(self):
        self._write_summary(self.root, "ds-c", seconds="1.3", rss="")
        result = self._run(datasets=("ds-a", "ds-b", "ds-c"))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self._read_rows(self.aggregate)[0]["mean_seconds"], "2.433333333333333")

    def test_finite_values_with_overflowing_sum_have_a_finite_mean(self):
        for path in (self.first, self.second):
            path.write_bytes(b"seconds\n1e308\n")
        result = self._run()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self._read_rows(self.aggregate)[0]["mean_seconds"], "1e+308")

    def _write_summary(self, outdir, dataset, seconds, rss):
        path = outdir / dataset / "degraded" / "seed1" / "summary.tsv"
        path.parent.mkdir(parents=True)
        fields = {
            "seconds": seconds,
            "peak_rss_bytes": rss,
            "eval_full_interval_or_truth_contained_recall": "0.33",
            "eval_path_full_recall": "0.005",
            "eval_truth_contained_in_assembly_recall": "0.005",
            "eval_mean_transcript_coverage": "0.56",
            "eval_kmer_recall": "0.85",
            "eval_kmer_precision": "0.98",
            "eval_uncontained_contigs": "28",
            "eval_path_chimeric_rate": "0.37",
            "assembly_records": "82",
            "assembly_bases": "55585",
            "assembly_n50": "1435",
            "report_component_path_phase_read_terminal_extend_ms": "100",
            "report_component_path_phase_boundary_join_ms": "50",
            "report_component_path_phase_boundary_join_candidate_generation_ms": "40",
            "report_component_path_read_terminal_preflight_prefix_accepted_candidates": "0",
            "report_component_path_read_terminal_preflight_suffix_accepted_candidates": "0",
            "report_component_path_read_terminal_extended_paths": "34",
        }
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(fields), delimiter="\t")
            writer.writeheader()
            writer.writerow(fields)
        return path

    def _read_rows(self, path):
        with path.open(newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
