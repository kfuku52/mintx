import csv
import io
import math
import unittest
from contextlib import redirect_stderr
from unittest.mock import patch

from bench import v3_peak_memory as peak


class PeakMemoryTests(unittest.TestCase):
    def test_revisit_retains_first_pair_and_checks_counters_and_order(self):
        rows = [dict.fromkeys(peak.FIELDS, "1")]
        rows[0].update(sample="X", counters_sha256="stable")
        extra = dict.fromkeys(peak.FIELDS, "2,3")
        extra.update(sample="X", counters_sha256="stable")
        with (patch.object(peak, "REVISIT", {"X": 2}),
              patch.object(peak.perf, "compare", return_value=extra) as compare,
              redirect_stderr(io.StringIO())):
            peak.revisit(rows, [("X", (), {})], {}, None)
            compare.assert_called_once_with(1, (), {}, {}, 2, None)
            self.assertEqual(rows[0]["repeats"], 3)
            for key in peak.FIELDS[4:]:
                self.assertEqual(rows[0][key], "1,2,3")
            peak.revisit(rows, [("X", (), {})], {}, None, {"X": 2})
            compare.assert_called_with(3, (), {}, {}, 2, None)
            self.assertEqual(rows[0]["repeats"], 5)
            for key in peak.FIELDS[4:]:
                self.assertEqual(rows[0][key], "1,2,3,2,3")
            extra["counters_sha256"] = "changed"
            with self.assertRaisesRegex(ValueError, "between visits"):
                peak.revisit(rows, [("X", (), {})], {}, None)

    def test_evidence_has_every_pair_and_frozen_fasta(self):
        path = peak.perf.FROZEN.with_name("v3_peak_memory_2026-12-23.tsv")
        with path.open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            self.assertEqual(tuple(rows.fieldnames), peak.FIELDS)
            for row, (name, _, frozen) in zip(rows, peak.perf.panel(), strict=True):
                with self.subTest(sample=name):
                    self.assertEqual(row["sample"], name)
                    for tag in ("base", "candidate"):
                        self.assertEqual(row[tag + "_sha256"], frozen["sha256"])
                    n = int(row["repeats"])
                    self.assertEqual(n, peak.PAIRS.get(name, 1) + peak.REVISIT.get(name, 0)
                                     + peak.TIMING.get(name, 0))
                    for key in peak.FIELDS[4:]:
                        values = list(map(float, row[key].split(",")))
                        self.assertEqual(len(values), n)
                        self.assertTrue(all(math.isfinite(v) and v > 0 for v in values))

    def test_even_identical_builds_must_match_historical_counters(self):
        row = dict.fromkeys(peak.FIELDS, "1")
        row.update(sample="X", counters_sha256="0" * 64)
        with (patch.object(peak.perf, "panel", return_value=[("X", (), {})]),
              patch.object(peak.perf, "compare", return_value=row),
              redirect_stderr(io.StringIO()),
              self.assertRaisesRegex(ValueError, "non-timing reports")):
            peak.run({}, None, io.StringIO())


if __name__ == "__main__":
    unittest.main()
