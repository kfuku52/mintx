import gzip
import hashlib
import json
import random
import statistics
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import paired_end_rescue as pe


class FilterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.binary = Path(cls.temp.name) / "support"
        subprocess.run(["rustc", "--edition=2021", "-O", pe.PE_SOURCE, "-o", cls.binary], check=True)

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.paths = [self.root / name for name in
                      ("base.fa", "nt.fa", "r1.fq.gz", "r2.fq.gz", "pe1.fa", "pe2.fa")]
        dna = random.Random(1138)
        self.seqs = ["".join(dna.choices("ACGT", k=450)) for _ in range(3)]
        self.base, self.nt = [], []
        for i, seq in enumerate(self.seqs):
            self.base.extend([(f"l{i}", pe.pilot.rc(seq[:300])), (f"r{i}", seq[180:])])
            self.nt.append(f">pilot_{4*i+1}_{4*i+2}_120 mm=0 via=nt\n{seq}\n")
        self.paths[0].write_text("".join(f">{name}\n{seq}\n" for name, seq in self.base))
        self.paths[1].write_text("".join(self.nt))

    def reads(self, pairs):
        for n, reads in enumerate(zip(*pairs)):
            with gzip.open(self.paths[2+n], "wt") as out:
                for i, read in enumerate(reads):
                    out.write(f"@spot.{i} instrument/{n+1}\n{read}\n+\n{'I'*len(read)}\n")

    def run_filter(self, ok=True):
        result = subprocess.run([self.binary, *self.paths], capture_output=True, text=True)
        if ok:
            self.assertEqual(result.returncode, 0, result.stderr)
            (self.root / "pe.txt").write_text(result.stdout)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def test_ordered_subsets_and_counts(self):
        a, b, c = self.seqs
        rc = pe.pilot.rc
        self.reads([(a[110:210], rc(a[260:360])), (a[110:200], rc(a[270:360])),
                    (c[110:210], rc(b[260:360])), (b[110:210], rc(b[260:360])),
                    (rc(b[260:360]), b[100:210]), (c[110:210], c[300:400])])
        result = self.run_filter()
        self.assertEqual(self.paths[4].read_text(), "".join(self.nt[:2]))
        self.assertEqual(self.paths[5].read_text(), self.nt[1])
        self.assertEqual(result.stdout.splitlines()[1:], [
            "pilot_1_2_120 2 1", "pilot_5_6_120 2 2", "pilot_9_10_120 0 0"])
        (self.root / "nt.txt").write_text("aa_candidates=0 aa_added=0 added=3")
        groups, _, _ = pe.verify_support(self.root, self.base, 6)
        self.assertEqual([len(g) for g in groups.values()], [3, 2, 1])
        with self.assertRaisesRegex(ValueError, "proposal count"):
            pe.verify_support(self.root, self.base, 5)
        self.paths[5].write_text(self.nt[0])
        with self.assertRaisesRegex(ValueError, "ordered subset"):
            pe.verify_support(self.root, self.base, 6)
        self.paths[4].unlink()
        self.paths[5].unlink()
        self.assertEqual(result.stdout, self.run_filter().stdout)
        self.assertEqual(self.paths[5].read_text(), self.nt[1])

    def test_empty_nt_still_validates_truncated_gzip(self):
        self.paths[1].write_bytes(b"")
        self.reads([("A", "N")])
        second = self.paths[3]
        second.write_bytes(second.read_bytes()[:-5])
        self.run_filter(ok=False)
        self.assertFalse(self.paths[4].exists())
        self.reads([("A", "N")])
        self.assertEqual(self.run_filter().stdout, "pairs=1 anchors=0\n")
        for path in self.paths[4:]:
            self.assertEqual(path.read_bytes(), b"")

    def test_refuse_overwriting_inputs(self):
        self.reads([("A", "N")])
        self.paths[4] = self.paths[0]
        prior = self.paths[0].read_bytes()
        self.run_filter(ok=False)
        self.assertEqual(self.paths[0].read_bytes(), prior)


class RunnerTests(unittest.TestCase):
    def test_warmup_alternation_and_changed_support(self):
        with tempfile.TemporaryDirectory() as folder:
            fa = Path(folder) / "base.fa"
            order = []

            def run(cmd, stats):
                order.append(cmd[0])
                if cmd[0] == "nt":
                    cmd[3].write_bytes(b"x")
                else:
                    cmd[5].write_bytes(b"")
                    cmd[6].write_bytes(b"")
                stats.write_text("stable" if len(order) < 10 else "changed")
                return len(order), 2, 3

            with patch.object(pe.pilot, "run_pass", side_effect=run):
                results = pe.measure(["nt", "pe"], fa, ["r1", "r2"], 0, 2)
                self.assertEqual(order, ["nt", "pe", "nt", "pe", "pe", "nt"])
                self.assertEqual(results["pe"]["wall_s_runs"], "4.000000,5.000000")
                self.assertEqual(float(results["nt"]["wall_s"]), 4.5)
                with self.assertRaisesRegex(ValueError, "inconsistent pe"):
                    pe.measure(["nt", "pe"], fa, ["r1", "r2"], 0, 2)

    def test_full_panel_evidence(self):
        rows = pe.read_rows(pe.EVIDENCE)
        old = pe.baseline()
        panel = json.loads(pe.stage.PRIOR.read_text())["other_bulk"]["samples"]
        self.assertEqual(len(rows), 45)
        self.assertEqual([(r["sample"], r["mode"]) for r in rows],
                         [(s, mode) for s in panel for mode in pe.MODES])
        self.assertEqual(pe.stage.digest(pe.NT_SOURCE), pe.NT_SHA)
        for i in range(0, 45, 3):
            nt, one, two = rows[i:i+3]
            sample = nt["sample"]
            branch = old[sample]
            for r in (nt, one, two):
                with self.subTest(sample=sample, mode=r["mode"]):
                    self.assertEqual(r["base_sha256"], branch["sha256"])
                    self.assertRegex(r["added_sha256"], r"^[0-9a-f]{64}$")
                    n = int(r["added"])
                    self.assertEqual(int(r["outputs"]), int(branch["outputs"]) + n)
                    if n == 0:
                        self.assertEqual(r["added_sha256"], hashlib.sha256(b"").hexdigest())
                    for key in ("pairs", "eligible", "low_eligible"):
                        self.assertEqual(r[key], branch[key])
                    for key, ref in zip(pe.pilot.SCORES, ("base90", "base95", "base_low90")):
                        self.assertEqual(r[ref], branch[key])
                        self.assertTrue(0 <= int(r[key]) - int(branch[key]) <= int(r["extra_bi90"]))
                    self.assertEqual(n, sum(int(r[k]) for k in ("mm0", "mm1_2", "mm3plus")))
                    self.assertTrue(0 <= int(r["span90"]) <= int(r["extra_q90"]) <= n)
                    self.assertTrue(0 <= int(r["conflict"]) <= n - int(r["span90"]))
                    self.assertTrue(0 <= int(r["old_only90"]) <= int(r["extra_bi90"]) <= n)
                    self.assertTrue(0 <= int(r["fragments"]) <= int(r["raw_pairs"]) <= int(r["pairs"]))
                    m, o, e = [int(r[k]) for k in ("match90", "outputs", "eligible")]
                    self.assertAlmostEqual(float(r["f1_90"]), 2*m/(o+e))
                    self.assertAlmostEqual(float(r["precision90"]), m/o)
                    self.assertAlmostEqual(float(r["recall90"]), m/e)
                    for key in pe.pilot.RESOURCES:
                        values = list(map(float, r[key + "_runs"].split(",")))
                        self.assertEqual(len(values), 4 if sample in pe.stage.REPEAT else 1)
                        self.assertGreater(min(values), 0)
                        self.assertAlmostEqual(statistics.median(values), float(r[key]))
                        self.assertEqual(one[key + "_runs"], two[key + "_runs"])
            for key in ("added", *pe.pilot.SCORES, *pe.AUDIT, "raw_pairs", "fragments"):
                self.assertTrue(int(nt[key]) >= int(one[key]) >= int(two[key]), (sample, key))
            self.assertEqual(nt["raw_pairs"], one["raw_pairs"])
            self.assertEqual(nt["fragments"], one["fragments"])
            self.assertEqual(int(one["fragments"]) - int(two["fragments"]),
                             int(one["added"]) - int(two["added"]))
            self.assertGreaterEqual(int(two["fragments"]), 2 * int(two["added"]))
            for first, second in [(nt, one), (one, two)]:
                self.assertEqual(first["added"] == second["added"],
                                 first["added_sha256"] == second["added_sha256"])

    def test_check_requires_exact_non_resource_columns(self):
        rows = pe.read_rows(pe.EVIDENCE)
        pe.check(rows, pe.EVIDENCE)
        sample = "SRR22878494"
        subset = [r for r in rows if r["sample"] == sample]
        subset[0]["wall_s"] = "9999"
        pe.check(subset, pe.EVIDENCE, sample)
        subset[0]["added_sha256"] = "different"
        with self.assertRaisesRegex(ValueError, "added_sha256"):
            pe.check(subset, pe.EVIDENCE, sample)

    def test_report_totals_and_consistency(self):
        rows = pe.read_rows(pe.EVIDENCE)
        branch = pe.baseline()
        expected = [
            (590, 31, 10, 0, 423, 16, 76, 75, 8, 7),
            (46, 8, 3, 0, 40, 1, 76, 75, 6, 5),
            (16, 2, 1, 0, 16, 0, 45, 45, 2, 4),
        ]
        for i, totals in enumerate(expected):
            group = rows[i::3]

            def total(key):
                return sum(int(r[key]) for r in group)

            gains = [total(k) - sum(int(b[k]) for b in branch.values()) for k in pe.pilot.SCORES]
            f1 = [float(r["f1_90"]) - float(branch[r["sample"]]["f1_90"]) for r in group]
            self.assertEqual((total("added"), *gains, total("span90"), total("conflict"),
                              total("raw_pairs"), total("fragments"),
                              sum(d > 0 for d in f1), sum(d < 0 for d in f1)), totals)


if __name__ == "__main__":
    unittest.main()
