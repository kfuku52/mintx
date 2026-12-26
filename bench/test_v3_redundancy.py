"""Offline checks for paired 0.7.0 evidence and repeat validation."""
import csv
from pathlib import Path
import unittest

import v3_redundancy as v


class ComparisonTests(unittest.TestCase):
    def test_repeat_requires_matching_build_reads_and_outputs(self):
        first = dict(binary_sha256="binary", input_sha256="inputs",
                     outputs={k: k for k in v.OUTPUTS})
        other = dict(first, outputs={**first["outputs"], "report.tsv": "timings"})
        v.compare(other, first)
        for key in ("input_sha256", "binary_sha256"):
            with self.assertRaises(ValueError):
                v.compare({**other, key: "different"}, first)
        for key in ("full.fa", "rep.fa", "map.tsv", "confidence.tsv"):
            with self.assertRaises(ValueError):
                v.compare(dict(other, outputs={**other["outputs"], key: "changed"}), first)

    def test_evidence(self):
        table = v.p.EVIDENCE/"v3_redundancy.tsv"
        meta = v.r.read(table.with_suffix(".json"))
        self.assertEqual(meta["tsv_sha256"], v.sha(table))
        self.assertEqual(meta["files"], v.FILES)
        self.assertEqual(meta["driver_sha256"], v.sha(Path(v.__file__)))
        for name in meta["files"]:
            self.assertFalse(Path(name).is_absolute())
            self.assertTrue((v.plan.ROOT/name).is_file())
        self.assertEqual(meta["snapshot_sha256"], v.panel.SNAPSHOT)
        self.assertEqual(meta["package_sha256"], v.campaign.PACKAGE)
        self.assertEqual(meta["lock_sha256"], v.sha(v.plan.LOCK))
        self.assertEqual(meta["source_sha256"]["baseline"], v.BASE)
        self.assertNotEqual(*meta["binaries_sha256"].values())
        self.assertEqual(meta["minimap2_source_sha256"], v.panel.l.MM_SOURCE)
        self.assertEqual(meta["bacterial_index_sha256"], v.panel.INDEX_SHA)
        self.assertEqual((meta["pairs"], meta["threads"], meta["seed"]), (5000000, 4, v.plan.SEED))
        self.assertEqual(list(meta["inputs"]), list(v.RUNS))
        with table.open() as f:
            reader = csv.DictReader(f, delimiter="\t")
            self.assertEqual(reader.fieldnames, v.FIELDS)
            rows = list(reader)
        self.assertEqual(len(rows), 4*len(v.RUNS))
        results = {(x["run"], x["build"], x["catalog"]): x for x in rows}
        for run in v.RUNS:
            sample = v.p.SAMPLES[run]
            data = meta["inputs"][run]
            self.assertEqual(data["raw_sha256"], [m["sha256"] for m in sample["raw"]])
            self.assertEqual(data["accession"], sample["accession"])
            self.assertEqual(len(set(data["mates_sha256"])), 2)
            self.assertEqual(data["reference_comparison"], sample["reference_comparison"])
            for value in [*data["mates_sha256"], data["eligible_sha256"], data["qc_receipt_sha256"],
                          data["command_sha256"], *data["references"].values()]:
                self.assertRegex(value, "^[0-9a-f]{64}$")
            for build in v.BUILDS:
                full, rep = [results[run, build, kind] for kind in ("full", "rep")]
                self.assertLessEqual(int(rep["records"]), int(full["records"]))
                self.assertLessEqual(int(rep["bases"]), int(full["bases"]))
                for key in ("seconds", "repeat_seconds", "rss_bytes", "repeat_rss_bytes"):
                    self.assertGreater(float(full[key]), 0)
                    self.assertEqual(rep[key], "")
                for key in ("recheck_seconds", "recheck_rss_bytes"):
                    self.assertEqual(rep[key], "")
                    if run in v.RECHECK:
                        self.assertGreater(float(full[key]), 0)
                    else:
                        self.assertEqual(full[key], "")
                for row in (full, rep):
                    n = int(row["records"])
                    t = int(row["targets"])
                    self.assertEqual(t, data["eligible"])
                    self.assertGreaterEqual(int(row["bases"]), 150*n)
                    self.assertTrue(0 <= int(row["short"]) <= n)
                    self.assertTrue(0 <= int(row["short_hits"]) <= int(row["short_targets"]) <= t)
                    self.assertTrue(0 <= int(row["D"]) <= int(row["C"]) <= int(row["n"]))
                    for digest in ("fasta", "marker", "summary", "genome_paf"):
                        self.assertRegex(row[digest+"_sha256"], "^[0-9a-f]{64}$")
                    if run in v.p.BACTERIA:
                        self.assertEqual(row["n"], "116")
                        self.assertEqual(row["partial"] + row["matches"] + row["bi90_f1_pct"], "")
                        self.assertRegex(row["recovered_sha256"], "^[0-9a-f]{64}$")
                        self.assertTrue(int(row["short_hits"]) <= int(row["cds"]) <= t)
                    else:
                        self.assertEqual(row["n"], "125")
                        self.assertEqual(row["cds"] + row["recovered_sha256"], "")
                        self.assertRegex(row["rna_paf_sha256"], "^[0-9a-f]{64}$")
                        m = int(row["matches"])
                        self.assertTrue(0 <= int(row["partial"]) <= n-m)
                        self.assertAlmostEqual(float(row["bi90_f1_pct"]), 200*m/(n+t), places=7)
            before, after = [results[run, build, "full"] for build in v.BUILDS]
            self.assertLess(int(after["records"]), int(before["records"]))
            if run in v.p.BACTERIA:
                self.assertEqual(before["recovered_sha256"], after["recovered_sha256"])
            else:
                self.assertGreater(float(after["bi90_f1_pct"]), float(before["bi90_f1_pct"]))
                self.assertLess(int(after["partial"]), int(before["partial"]))
        duplicates = [sum(int(results[run, build, "full"]["D"]) for run in v.RUNS
                          if run in v.p.BACTERIA) for build in v.BUILDS]
        self.assertLess(duplicates[1], duplicates[0])


if __name__ == "__main__":
    unittest.main()
