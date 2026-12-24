import csv
import io
import math
import unittest
from contextlib import redirect_stderr
from unittest.mock import patch

from bench import v3_spectrum as spectrum


class SpectrumTests(unittest.TestCase):
    def test_evidence_matches_frozen_outputs_counters_and_sample_order(self):
        perf = spectrum.peak.perf
        path = perf.FROZEN.with_name("v3_spectrum_2026-12-24.tsv")
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        for row, (name, _, frozen) in zip(rows, perf.panel(), strict=True):
            with self.subTest(sample=name):
                self.assertEqual(row["sample"], name)
                self.assertEqual(row["base_sha256"], frozen["sha256"])
                self.assertEqual(row["candidate_sha256"], frozen["sha256"])
                n = int(row["repeats"])
                self.assertGreaterEqual(n, 5 if name in {"SRR12141748", "SRR4733601"} else 3)
                for key, value in row.items():
                    if key.endswith("_runs"):
                        runs = list(map(float, value.split(",")))
                        self.assertEqual(len(runs), n)
                        self.assertTrue(all(math.isfinite(x) and x > 0 for x in runs))
        out = io.StringIO()
        spectrum.write(rows, out)
        self.assertEqual(out.getvalue(), path.read_text())
        rows[0]["counters_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "non-timing"):
            spectrum.write(rows, io.StringIO())

    def test_recheck_continues_order_and_keeps_all_series(self):
        row = dict.fromkeys(spectrum.FIELDS, "1,2,3")
        row.update(sample="X", repeats=3, counters_sha256="same")
        extra = dict.fromkeys(spectrum.FIELDS, "4,5,6,7")
        extra.update(sample="X", repeats=4, counters_sha256="same")
        with (patch.object(spectrum.peak.perf, "panel", return_value=[("X", (), {})]),
              patch.object(spectrum.peak.perf, "compare", return_value=extra) as compare,
              redirect_stderr(io.StringIO())):
            spectrum.recheck([row], {}, None, ["X"])
            compare.assert_called_once_with(3, (), {}, {}, 4, None)
            self.assertEqual(row["repeats"], 7)
            for key in spectrum.FIELDS:
                if key.endswith("_runs"):
                    self.assertEqual(row[key], "1,2,3,4,5,6,7")
            extra["counters_sha256"] = "different"
            with self.assertRaisesRegex(ValueError, "between visits"):
                spectrum.recheck([row], {}, None, ["X"])


if __name__ == "__main__":
    unittest.main()
