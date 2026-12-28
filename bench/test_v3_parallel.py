import csv
import io
import math
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

from bench import v3_parallel as parallel


class ParallelTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        template = self.root / "template"
        template.write_bytes(b">one\nACGT\n")
        self.frozen = dict(sample="DRR016127", pairs="7", outputs="1", appended="0",
                           sha256=parallel.perf.digest(template))
        self.fields = dict(engine="v3", organism="eukaryote", input_records="14", threads="4",
                           correction="false", output_records="1", orf_branch_paths="0")
        self.history = dict(correction="false",
                            counters_sha256=parallel.scaling.fingerprint(self.fields.items()))
        self.calls = []
        self.changes = {}

    def timed(self, command):
        self.calls.append(command[0])
        i = len(self.calls)
        data = dict(self.fields, threads=command[7])
        data.update(self.changes.get(i, {}))
        data.update(dict.fromkeys(parallel.perf.PHASES, str(i)))
        command[-3].write_text("".join(f"{k}\t{v}\n" for k, v in data.items()))
        command[-1].write_bytes((self.root / "template").read_bytes())
        return 1, 2, 3

    def compare(self, threads, previous=None):
        with patch.object(parallel.perf, "timed", self.timed), \
                patch.object(parallel, "explicit_outputs", return_value=[]), redirect_stderr(io.StringIO()):
            return parallel.compare(dict(base="B", candidate="C"), ("left", "right"), threads,
                                    "plain", 0, self.frozen, self.history, self.root, previous)

    def test_order_warmup_repeat_counts_and_timer_series(self):
        row = self.compare(8)
        self.assertEqual(self.calls, list("CBBCCBBCCB"))
        self.assertEqual(row["repeats"], 4)
        self.assertEqual(row["base_build_ms_runs"], "3,6,7,10")
        self.assertEqual(row["candidate_build_ms_runs"], "4,5,8,9")
        self.calls.clear()
        self.assertEqual(self.compare(1)["repeats"], 2)
        self.frozen["sample"] = "control"
        self.assertEqual(self.compare(4)["repeats"], 1)

    def test_revisit_after_odd_pairs_preserves_runs_and_rechecks_counters(self):
        self.frozen["sample"] = "control"
        first = self.compare(4)
        self.assertFalse(parallel.revisit(first))
        first["candidate_rss_mib_runs"] = "4"
        self.assertTrue(parallel.revisit(first))
        row = self.compare(4, first)
        self.assertEqual(row["repeats"], 5)
        self.assertEqual(row["base_build_ms_runs"], "3,8,9,12,13")
        self.assertEqual(row["candidate_build_ms_runs"], "4,7,10,11,14")
        self.assertEqual(row["first"], "base")
        first["counters_sha256"] = "wrong"
        with self.assertRaisesRegex(ValueError, "changed counters"):
            self.compare(4, first)

    def test_counters_checked_even_for_warmups_and_extra_pairs(self):
        for i in (1, 2, 5, 10):
            self.calls.clear()
            self.changes = {i: {"added": "yes"}}
            with self.assertRaisesRegex(ValueError, "non-timing"):
                self.compare(8)
        self.calls.clear()
        self.changes = {1: {"threads": "4"}}
        with self.assertRaisesRegex(ValueError, "effective threads"):
            self.compare(8)
        self.changes.clear()
        self.frozen["sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "frozen FASTA"):
            self.compare(1)

    def test_evidence_against_frozen_panel(self):
        with parallel.HISTORY.open() as stream:
            history = {r["sample"]: r for r in csv.DictReader(stream, delimiter="\t")}
        panel = {name: frozen for name, _, frozen in parallel.perf.panel()}
        expected = {(s, "gzip", 4) for s in panel}
        expected.update((s, "gzip", t) for s in parallel.SCALE for t in (1, 8))
        expected.update(("DRR016127", "plain", t) for t in (1, 4, 8))
        with parallel.HISTORY.with_name("v3_parallel_2026-12-24.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertCountEqual([(r["sample"], r["layout"], int(r["threads"])) for r in rows], expected)
        fingerprints = {}
        for offset, row in enumerate(rows):
            name, t = row["sample"], int(row["threads"])
            n = int(row["repeats"])
            self.assertEqual(row["first"], parallel.perf.order(offset, 0)[0])
            self.assertEqual(row["correction"], history[name]["correction"])
            self.assertGreaterEqual(n, 4 if t == 8 else (2 if name in parallel.SCALE else 1))
            counters = row["counters_sha256"]
            self.assertEqual(fingerprints.setdefault((name, t), counters), counters)
            if t == 4:
                self.assertEqual(counters, history[name]["counters_sha256"])
            for tag in parallel.scaling.TAGS:
                self.assertEqual(row[tag + "_sha256"], panel[name]["sha256"])
                for metric in parallel.perf.METRICS:
                    series = list(map(float, row[f"{tag}_{metric}_runs"].split(",")))
                    self.assertEqual(len(series), n)
                    self.assertTrue(all(math.isfinite(v) and v > 0 for v in series))


if __name__ == "__main__":
    unittest.main()
