import csv
import json
import statistics
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import one_to_one_recovery as recovery
from bench import orf_default_comparison as comparison


class OrfComparisonTests(unittest.TestCase):
    def test_child_failure_propagates(self):
        with self.assertRaises(subprocess.CalledProcessError) as error:
            comparison.timed([sys.executable, "-B", "-S", "-c", "raise SystemExit(7)"])
        self.assertEqual(error.exception.returncode, 7)

    def test_thresholds_and_independent_matching(self):
        with tempfile.TemporaryDirectory() as tmp:
            quant = Path(tmp) / "quant.sf"
            quant.write_text("Name\tTPM\nA\t5\nB\t1\nC\t4.99\nD\t0.99\nE\t7\n")
            eligible, low = comparison.expression_groups(quant)
            self.assertEqual(low, {"B", "C"})
            paf = Path(tmp) / "test.paf"
            paf.write_text(
                "q1\t100\t0\t100\t+\tA\t100\t0\t100\t95\t100\t60\n"
                "q1\t100\t0\t100\t-\tB\t100\t0\t100\t95\t100\t0\ttp:A:S\n"
                "q2\t200\t0\t180\t+\tC\t200\t20\t200\t171\t180\t30\n"
                "q3\t200\t0\t190\t+\tD\t200\t10\t200\t190\t190\t30\n"
                "q4\t200\t0\t179\t+\tE\t179\t0\t179\t179\t179\t60\n"
                "q5\t179\t0\t179\t+\tE\t200\t0\t179\t179\t179\t60\n"
                "q6\t99\t0\t99\t+\tE\t100\t0\t99\t99\t99\t60\n"
                "q7\t100\t0\t100\t+\tE\t100\t0\t100\t94\t100\t60\n"
                "q8\t200\t0\t190\t+\tA\t200\t10\t200\t190\t190\t30\n"
            )
            counts, hits = comparison.score(paf, eligible, low)
            self.assertEqual(counts, dict(match90=3, match95=2, low90=2))
            self.assertEqual(hits["match90"], {"A", "B", "C"})
            self.assertEqual(hits["query90"], {"q1", "q2", "q3", "q5", "q8"})
            for group, ids, threshold in (("match90", eligible, 90), ("match95", eligible, 95),
                                          ("low90", low, 90)):
                expected = recovery.summarize(paf, ids)[f"bi{threshold}"]
                self.assertEqual(counts[group], expected["one_to_one"])
            # With q1 alone either A or B can be matched. The low-only optimum is still one.
            paf.write_text("".join(paf.read_text().splitlines(keepends=True)[:2]))
            counts, hits = comparison.score(paf, eligible, low)
            self.assertEqual(counts, dict(match90=1, match95=1, low90=1))
            self.assertEqual(hits["match90"], {"A", "B"})

    def test_balanced_repeats(self):
        for position in zip(*(comparison.order(i) for i in range(4))):
            self.assertCountEqual(position, comparison.FLAGS)

    def test_fixed_panel_ignores_other_work_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            holdout = work / "dec02-evening/comparison/holdout"
            duplicate = work / "dec20-other/newfly"
            duplicate.mkdir(parents=True)
            (duplicate / "ena.json").write_text('{"run_accession":"SRR4733601"}')
            (holdout / "extra").mkdir(parents=True)
            for name in ("reads_1.fq.gz", "reads_2.fq.gz", "quant.sf"):
                (holdout / "extra" / name).touch()
            with patch.multiple(comparison, WORK=work, ISO=work / "dec19-isoforms",
                                PLANT=work / "shirokane-v3-busco-20261220"):
                inputs = dict(comparison.libraries())
            panel = json.loads(comparison.PRIOR.read_text())["other_bulk"]["samples"]
            self.assertEqual(inputs.keys(), panel.keys())
            self.assertEqual(inputs["SRR22878494"], (
                holdout / "data/reads_1.fq.gz", holdout / "data/reads_2.fq.gz", holdout / "salmon/quant.sf"
            ))
            self.assertEqual(inputs["SRR4733601"][0], work / "dec20-fragments/newfly/r1.fq.gz")
            self.assertEqual(len({p for triple in inputs.values() for p in triple}), 45)

    def test_resume_rejects_changed_inputs_and_prior_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            files = tuple(Path(tmp) / name for name in ("R1", "R2", "quant.sf"))
            for path in files:
                path.write_text(path.name)
            sample = "SRR22878494"
            rows = [r for r in self.evidence() if r["sample"] == sample]
            fingerprint = comparison.digest(*files)
            for row in rows:
                row["inputs_sha256"] = fingerprint
            tsv = Path(tmp) / "scores.tsv"
            with tsv.open("w") as stream:
                writer = csv.DictWriter(stream, rows[0].keys(), delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
            prior = json.loads(comparison.PRIOR.read_text())["other_bulk"]["samples"][sample]
            args = (tsv, {sample: prior}, {sample: files})
            self.assertEqual(len(comparison.load_accuracy(*args)), 4)
            with self.assertRaisesRegex(ValueError, "changed inputs"):
                comparison.load_accuracy(tsv, {sample: prior}, {sample: (files[1], files[0], files[2])})
            prior["change"]["sha256"]["tx.fa"] = "0" * 64
            with self.assertRaisesRegex(ValueError, "both FASTA differs"):
                comparison.load_accuracy(*args)

    def evidence(self):
        with Path("docs/evidence/v3_orf_default_comparison.tsv").open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_evidence(self):
        prior = json.loads(comparison.PRIOR.read_text())
        panel = prior["other_bulk"]["samples"]
        rows = self.evidence()
        self.assertEqual(len(rows), 60)
        self.assertCountEqual([(r["sample"], r["mode"]) for r in rows],
                              [(s, m) for s in panel for m in comparison.FLAGS])
        for row in rows:
            sample, mode = row["sample"], row["mode"]
            info = panel[sample]
            old, delta = info["before"], info["change"]
            self.assertEqual(row["species"], info["species"])
            self.assertEqual(int(row["pairs"]), info["pairs"])
            self.assertEqual(int(row["eligible"]), old["eligible"])
            self.assertEqual(int(row["low_eligible"]), old["low"])
            self.assertRegex(row["sha256"], r"^[0-9a-f]{64}$")
            m, n, e = map(int, (row["match90"], row["outputs"], row["eligible"]))
            self.assertLessEqual(int(row["low90"]), min(m, old["low"]))
            self.assertLessEqual(int(row["match95"]), m)
            self.assertLessEqual(m, min(n, e))
            self.assertAlmostEqual(float(row["precision90"]), m / n)
            self.assertAlmostEqual(float(row["recall90"]), m / e)
            self.assertAlmostEqual(float(row["f1_90"]), 2 * m / (n + e))
            if mode == "both":
                self.assertEqual(row["sha256"], delta["sha256"]["tx.fa"])
                self.assertEqual(n, old["output_records"] + delta["added"])
                self.assertEqual(m, old["one90"] + delta["delta_one90"])
                self.assertEqual(int(row["low90"]), old["low_one"] + delta["delta_low_one"])
            if sample == prior["timing"]["run"]:
                candidate, = [r for r in prior["timing"]["sanity"][mode] if r["version"] == "candidate"]
                self.assertEqual(row["sha256"], candidate["sha"])

    def test_measurements(self):
        for row in self.evidence():
            sample = row["sample"]
            self.assertTrue(row["wall_s"] and row["cpu_s"] and row["rss_mib"], f"missing timing for {sample}")
            self.assertEqual(int(row["repeats"]), 4 if sample in comparison.REPEAT else 1)
            for key in ("wall_s", "cpu_s", "rss_mib"):
                runs = list(map(float, row[key + "_runs"].split(",")))
                self.assertEqual(len(runs), int(row["repeats"]))
                self.assertGreater(min(runs), 0)
                self.assertAlmostEqual(float(row[key]), statistics.median(runs), delta=1.01e-6)
