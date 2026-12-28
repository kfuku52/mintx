import csv
from contextlib import chdir
import statistics
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import v3_performance as perf


class EvidenceTests(unittest.TestCase):
    def test_panel_resolves_from_the_script_outside_the_repository(self):
        root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as directory, chdir(directory):
            panel = perf.panel()
            for (sample, paths, _), (name, relative) in zip(panel, perf.libraries(), strict=True):
                self.assertEqual(sample, name)
                self.assertEqual(paths, tuple(root / path for path in relative))

    def test_panel_hashes_counts_and_raw_medians(self):
        path = perf.FROZEN.with_name("v3_performance_2026-12-23.tsv")
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        totals = {phase: [0, 0] for phase in perf.PHASES}
        for row, (sample, _, frozen) in zip(rows, perf.panel(), strict=True):
            with self.subTest(sample=sample):
                self.assertEqual(row["sample"], sample)
                self.assertEqual(row["outputs"], frozen["outputs"])
                self.assertEqual(row["orf_branch_paths"], frozen["appended"])
                self.assertGreater(int(row["fragment_links"]), 0)
                n = int(row["repeats"])
                self.assertGreaterEqual(n, 4 if sample in perf.REPEAT else 3)
                for i, tag in enumerate(("base", "candidate")):
                    self.assertEqual(row[tag + "_sha256"], frozen["sha256"])
                    for metric in perf.METRICS:
                        key = f"{tag}_{metric}"
                        values = list(map(float, row[key + "_runs"].split(",")))
                        self.assertEqual(len(values), n)
                        self.assertGreater(min(values), 0)
                        median = statistics.median(values)
                        if metric in totals:
                            totals[metric][i] += median
                        else:
                            self.assertAlmostEqual(float(row[key]), median, delta=1.01e-6)
        self.assertEqual(sum(int(r["fragment_scratch_bytes"]) for r in rows), 224157940)
        self.assertEqual(totals, dict(build_ms=[46525, 41339.5], simplify_ms=[7572, 6461],
                                      compact_ms=[4139, 3534.5], inference_ms=[11721.5, 11210.5],
                                      total_ms=[70013, 62656]))


class PerformanceTests(unittest.TestCase):
    def setUp(self):
        self.enterContext(patch.object(perf, "explicit_outputs",
                                       side_effect=lambda binary: ["--no-default-outputs"] if binary == "C" else []))
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        template = self.root / "template"
        template.write_bytes(b">a\nAGCT\n")
        self.paths = (template,) * 3
        self.expected = dict(inputs_sha256=perf.digest(*self.paths), sha256=perf.digest(template),
                             sample="A", pairs="7", outputs="1", appended="0")
        self.calls = []
        self.changes = {}

    def timed(self, command):
        self.calls.append(command[0])
        i = len(self.calls)
        self.assertEqual(command[1], "assemble")
        if command[0] == "C":
            self.assertEqual(command[2], "--no-default-outputs")
            command = command[:2] + command[3:]
        self.assertEqual(command[2::2], ["-1", "-2", "-t", "--scratch-dir", "--report", "-o"])
        self.assertEqual(command[7], "4")
        Path(command[-1]).write_bytes(self.paths[0].read_bytes())
        data = dict.fromkeys(perf.COUNTERS, "0")
        data.update(engine="v3", organism="eukaryote", threads="4", output_records="1",
                    input_records="14", **dict.fromkeys(perf.PHASES, i))
        data.update(self.changes.get(i, {}))
        Path(command[-3]).write_text("".join(f"{k}\t{v}\n" for k, v in data.items()))
        return i, i + 10, i + 20

    def compare(self):
        with patch.object(perf, "timed", self.timed):
            return perf.compare(0, self.paths, self.expected, dict(base="B", candidate="C"), 2, self.root)

    def test_warmups_order_raw_series_and_medians(self):
        row = self.compare()
        self.assertEqual(row["inputs_sha256"], self.expected["inputs_sha256"])
        self.assertEqual(int(row["input_records"]), 2 * int(self.expected["pairs"]))
        self.assertEqual(row["first"], perf.order(0, 0)[0])
        self.assertRegex(row["counters_sha256"], r"^[a-f0-9]{64}$")
        for tag in ("base", "candidate"):
            for metric in perf.METRICS:
                key = f"{tag}_{metric}"
                self.assertEqual(row[key], statistics.median(map(float, row[key + "_runs"].split(","))))
        self.assertEqual(self.calls, list("CBBCCB"))
        self.assertEqual(perf.order(1, 0), ("candidate", "base"))
        self.assertEqual(row["repeats"], 2)
        self.assertEqual(row["base_wall_s_runs"], "3,6")
        self.assertEqual(row["candidate_build_ms_runs"], "4,5")
        self.assertEqual(row["base_cpu_s"], 14.5)
        self.assertEqual(row["candidate_rss_mib"], 24.5)
        self.assertEqual(list(self.root.iterdir()), [self.paths[0]])

    def test_second_pass_keeps_original_pair_and_detects_changed_counters(self):
        bins = dict(base="B", candidate="C")
        with patch.object(perf, "timed", self.timed):
            first = perf.compare(0, self.paths, self.expected, bins, 1, self.root)
            row = perf.compare(0, self.paths, self.expected, bins, 3, self.root, first)
            self.assertEqual(self.calls, list("CBBCCBBC"))
            self.assertEqual(row["base_build_ms_runs"], "3,6,7")
            self.assertEqual(row["candidate_wall_s"], 5)
            self.changes[9] = {"unitigs": "1"}
            with self.assertRaisesRegex(ValueError, "between passes"):
                perf.compare(0, self.paths, self.expected, bins, 3, self.root, first)

    def test_checks_all_report_fields_including_warmups(self):
        for index in (1, 2, 4, 6):
            self.calls.clear()
            self.changes = {index: {"removed_bubbles": "7"}}
            with self.assertRaisesRegex(ValueError, "removed_bubbles"):
                self.compare()

    def test_input_and_output_must_match_independent_reference(self):
        self.expected["sha256"] = "a" * 64
        with self.assertRaisesRegex(ValueError, "frozen output"):
            self.compare()
        self.expected["inputs_sha256"] = "a" * 64
        with self.assertRaisesRegex(ValueError, "changed inputs"):
            self.compare()
        self.assertEqual(len(self.calls), 1)


if __name__ == "__main__":
    unittest.main()
