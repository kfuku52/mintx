from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import run_spike_in_benchmark as benchmark


class RunSpikeInBenchmarkTests(unittest.TestCase):
    def test_outputs_preserve_tmp_files_and_links(self) -> None:
        cases = (
            (benchmark.atomic_write_json, {"a": 1}, b'{\n  "a": 1\n}\n'),
            (benchmark.write_rows, [{"b": "1"}, {"a": "2"}], b"b\ta\r\n1\t\r\n\t2\r\n"),
        )
        for write, value, expected in cases:
            for link in (False, True):
                with (
                    self.subTest(writer=write.__name__, link=link),
                    tempfile.TemporaryDirectory() as root,
                ):
                    path = Path(root) / "output"
                    path.write_text("old")
                    scratch = Path(root) / "output.tmp"
                    if link:
                        scratch.symlink_to(Path(root) / "other")
                    scratch.write_text("keep")
                    before = set(Path(root).iterdir())

                    write(path, value)

                    self.assertEqual(path.read_bytes(), expected)
                    self.assertEqual(path.stat().st_mode, scratch.stat().st_mode)
                    self.assertEqual(scratch.is_symlink(), link)
                    self.assertEqual(scratch.read_text(), "keep")
                    self.assertEqual(set(Path(root).iterdir()), before)

    def test_failed_row_write_discards_header(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "output"
            path.write_text("old")
            with patch.object(
                csv.DictWriter, "writerows", side_effect=OSError("write failed")
            ):
                with self.assertRaisesRegex(OSError, "write failed"):
                    benchmark.write_rows(path, [{"a": "1"}])
            self.assertEqual(path.read_text(), "old")
            self.assertEqual(list(Path(root).iterdir()), [path])

    def test_failed_json_replace_preserves_destination(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "output"
            path.write_text("old")
            with patch.object(Path, "replace", side_effect=OSError("replace failed")):
                with self.assertRaisesRegex(OSError, "replace failed"):
                    benchmark.atomic_write_json(path, {"a": 1})
            self.assertEqual(path.read_text(), "old")
            self.assertEqual(list(Path(root).iterdir()), [path])

    def test_manifest_hash_verification(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            paths = [root_path / name for name in ("l", "r", "t", "c")]
            for index, path in enumerate(paths):
                path.write_text(str(index))
            left, right, truth, concentrations = paths
            manifest = root_path / "manifest.json"
            manifest.write_text(
                json.dumps(
                    {
                        "prepared": {
                            "reads": {
                                "left_sha256": benchmark.sha256(left),
                                "right_sha256": benchmark.sha256(right),
                            },
                            "combined_truth": {"sha256": benchmark.sha256(truth)},
                            "concentrations": {
                                "sha256": benchmark.sha256(concentrations)
                            },
                        }
                    }
                )
            )
            benchmark.verify_prepared_inputs(
                manifest, left, right, truth, concentrations
            )
            truth.write_text("changed")
            with self.assertRaises(SystemExit):
                benchmark.verify_prepared_inputs(
                    manifest, left, right, truth, concentrations
                )

    def test_resource_metrics_are_attached(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            metrics = root_path / "metrics.tsv"
            metrics.write_text("tool\tdataset\tspike_recall\nv2\td\t1\n")
            manifest = root_path / "manifest.json"
            manifest.write_text("{}")
            benchmark.enrich_metrics(
                metrics,
                "v2",
                "d",
                {
                    "seconds": "2.5",
                    "peak_rss_bytes": str(1024**3),
                    "peak_work_bytes": "10",
                },
                manifest,
                {"input_read_ends": 20, "spike_primary_mapping_rate": "0.1"},
            )
            with metrics.open(newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["actual_rnaseq"], "1")
            self.assertEqual(row["peak_ram_gib"], "1.00000000")
            self.assertEqual(row["input_read_ends"], "20")


if __name__ == "__main__":
    unittest.main()
