import csv
import hashlib
import json
import statistics
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import protein_syncmer_pilot as pilot


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class PilotTests(unittest.TestCase):
    def test_unique_increment_competition_and_conflict(self):
        with tempfile.TemporaryDirectory() as folder:
            paf = Path(folder) / "extra.paf"
            paf.write_text("shared\t200\t0\t200\t+\tA\t200\t0\t200\t200\t200\t60\n"
                           "new\t200\t0\t180\t+\tB\t200\t0\t180\t180\t180\t0\n"
                           "partial\t200\t10\t200\t+\tC\t400\t0\t190\t190\t190\t60\n")
            base = ({"left": {"A"}, "right": {"C"}}, {"q": {"A"}}, {"q": {"A"}})
            extra = pilot.edges(paf, {"A", "B", "C"})
            joins = {
                q: dict(key=q, mm=mm, overlap=120, start=30, end=150,
                        parents=("left", "right"), aa=q != "shared")
                for q, mm in zip(("shared", "new", "partial"), (0, 2, 3))
            }
            counts = pilot.matching(base, extra, joins, {"B"})
            result = pilot.audit(joins, {"shared", "lost"}, paf, base, extra, {"B"}, counts)
            self.assertEqual([result[k] for k in ("protein_unique", "lost_nt")], [2, 1])
            self.assertEqual([result["unique_" + k] for k in pilot.SCORES], [1, 0, 1])
            self.assertEqual([result[k] for k in ("mm0", "mm1_2", "mm3plus")], [1, 1, 1])
            self.assertEqual([result[k] for k in ("extra_q90", "span90", "conflict")], [3, 2, 1])
            self.assertEqual((result["extra_bi90"], result["old_only90"]), (2, 1))

    def test_competing_queries_and_low_group(self):
        with tempfile.TemporaryDirectory() as folder:
            tmp = Path(folder)
            a, b = tmp / "base", tmp / "extras"
            a.write_text("q\t200\t0\t190\t+\tA\t200\t0\t190\t181\t190\t60\n"
                         "q\t200\t0\t180\t-\tB\t200\t0\t180\t171\t180\t0\ttp:A:S\n")
            b.write_text("r\t200\t0\t190\t+\tA\t200\t0\t190\t181\t190\t60\n"
                         "s\t200\t0\t190\t+\tB\t200\t0\t190\t180\t190\t0\n"
                         "t\t200\t0\t179\t+\tB\t200\t0\t180\t179\t180\t60\n"
                         "t\t200\t0\t190\t+\tC\t200\t0\t190\t190\t190\t60\n")
            base, extra = (pilot.edges(p, {"A", "B"}) for p in (a, b))
            self.assertEqual(extra, ({"r": {"A"}, "t": {"C"}}, {"r": {"A"}}, {"r": {"A"}}))
            self.assertEqual(pilot.matching(base, extra, set(), {"B"}),
                             dict(match90=1, match95=1, low90=1))
            expected = dict(match90=2, match95=1, low90=1)
            self.assertEqual(pilot.matching(base, extra, {"r"}, {"B"}), expected)
            a.write_bytes(a.read_bytes() + b.read_bytes())
            self.assertEqual(pilot.stage.score(a, {"A", "B"}, {"B"})[0], expected)

    def test_inspect_reconstructs_and_rejects_bad_join(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "extra.fa"
            overlap = "ACTG" * 30
            left, right = "C" * 45, "T" * 45
            records = [("a", left + overlap), ("b", pilot.rc(overlap + right))]
            seq = left + overlap + right
            stats = dict(added=1, aa_added=0)
            header = ">pilot_0_3_120 mm=0 via=nt\n"
            path.write_text(header + seq + "\n")
            join, = pilot.inspect(path, records, stats).values()
            self.assertEqual((join["start"], join["end"], join["parents"]), (45, 165, ("a", "b")))
            with self.assertRaisesRegex(ValueError, "duplicate sequence"):
                pilot.inspect(path, records + [("c", pilot.rc(seq))], stats)
            path.write_text(header.replace("mm=0", "mm=1") + seq + "\n")
            with self.assertRaisesRegex(ValueError, "nucleotide support"):
                pilot.inspect(path, records, stats)
            path.write_text(header + seq[:-1] + "\n")
            with self.assertRaisesRegex(ValueError, "wrong join"):
                pilot.inspect(path, records, stats)

    def test_timing_and_determinism(self):
        with tempfile.TemporaryDirectory() as folder:
            tmp = Path(folder)
            with self.assertRaises(subprocess.CalledProcessError):
                pilot.run_pass([sys.executable, "-BS", "-c", "raise SystemExit(7)"], tmp / "counts")
            order = []

            def fake(command, stats):
                order.append(command[1])
                stats.write_text("added=0")
                command[3].write_bytes(b"" if len(order) < 11 else str(len(order)).encode())
                return len(order), 2, 3

            with patch.object(pilot, "run_pass", side_effect=fake):
                results = pilot.measure("test", tmp / "base", 0)
                self.assertEqual(order, ["protein", "nt"] + ["nt", "protein", "protein", "nt"] * 2)
                for row in results.values():
                    self.assertEqual(float(row["wall_s"]), 6.5)
                with self.assertRaisesRegex(ValueError, "inconsistent"):
                    pilot.measure("test", tmp / "base", 1)

    def test_evidence_and_frozen_counts(self):
        base = {r["sample"]: r for r in rows(pilot.BASE) if r["mode"] == "both"}
        prior = json.loads(pilot.stage.PRIOR.read_text())["other_bulk"]["samples"]
        self.assertEqual(pilot.stage.digest(pilot.BASE), pilot.FROZEN[pilot.BASE])
        results = rows(pilot.EVIDENCE)
        self.assertEqual(len(results), 30)
        self.assertEqual([(r["sample"], r["mode"]) for r in results],
                         [(s, mode) for s in prior for mode in pilot.MODES])
        for r in results:
            s, mode = r["sample"], r["mode"]
            old = base[s]
            with self.subTest(sample=s, mode=mode):
                self.assertEqual(r["base_sha256"], old["sha256"])
                self.assertEqual(r["base_sha256"], prior[s]["change"]["sha256"]["tx.fa"])
                self.assertRegex(r["added_sha256"], "^[0-9a-f]{64}$")
                added, n, e, m = (int(r[k]) for k in ("added", "outputs", "eligible", "match90"))
                if not added:
                    self.assertEqual(r["added_sha256"], hashlib.sha256(b"").hexdigest())
                self.assertEqual(n, int(old["outputs"]) + added)
                for k in ("eligible", "low_eligible"):
                    self.assertEqual(r[k], old[k])
                for k in pilot.SCORES:
                    gain = int(r[k]) - int(old[k])
                    self.assertTrue(0 <= gain <= int(r["extra_bi90"]) <= added)
                    self.assertTrue(0 <= int(r["unique_" + k]) <= min(gain, int(r["unique_bi90"])))
                self.assertTrue(int(r["match95"]) <= m <= min(e, n))
                self.assertLessEqual(int(r["low90"]), min(m, int(r["low_eligible"])))
                self.assertAlmostEqual(float(r["f1_90"]), 2 * m / (n + e))
                self.assertAlmostEqual(float(r["precision90"]), m / n)
                self.assertAlmostEqual(float(r["recall90"]), m / e)
                for k in pilot.RESOURCES:
                    series = list(map(float, r[k + "_runs"].split(",")))
                    self.assertEqual(len(series), 4)
                    self.assertGreater(min(series), 0)
                    self.assertAlmostEqual(float(r[k]), statistics.median(series), places=7)

    def test_candidate_accounting_and_bins(self):
        data = rows(pilot.EVIDENCE)
        for nt, pro in zip(data[::2], data[1::2]):
            with self.subTest(sample=nt["sample"]):
                self.assertEqual(nt["nt_capped"], pro["nt_capped"])
                for k, delta in (("candidates", "aa_only"), ("verified", "aa_verified")):
                    self.assertEqual(int(pro[k]), int(nt[k]) + int(pro[delta]))
                self.assertEqual(int(pro["added"]), int(nt["added"]) + int(pro["protein_unique"])
                                 - int(pro["lost_nt"]))
                self.assertEqual(int(nt["aa_candidates"]) + int(nt["aa_added"]), 0)
                for r in (nt, pro):
                    def count(*keys):
                        return sum(int(r[k]) for k in keys)

                    self.assertEqual(count("verified"), count("ambiguous", "duplicates", "added"))
                    self.assertTrue(count("verified") <= count("candidates"))
                    self.assertTrue(count("protein_unique") <= count("aa_added") <= count("aa_verified")
                                    <= count("aa_only") <= count("aa_candidates") <= count("candidates"))
                    self.assertTrue(count("span90") <= count("extra_q90") <= count("added"))
                    self.assertTrue(count("old_only90") <= count("extra_bi90") <= count("extra_q90"))
                    self.assertEqual(count("added"), count("mm0", "mm1_2", "mm3plus"))
                    self.assertEqual(count("protein_unique"), count("unique_mm0", "unique_mm1_2", "unique_mm3plus"))
                    for key in ("mm0", "mm1_2", "mm3plus"):
                        self.assertLessEqual(count("unique_" + key), count(key))
                    self.assertTrue(count("mm1_2", "mm3plus") <= count("variable_verified") <= count("verified"))
                    self.assertTrue(90 * count("added") <= count("overlap_bp") <= 180 * count("added"))
                    self.assertLessEqual(100 * count("mm_bp"), 8 * count("overlap_bp"))

    def test_rerun_ignores_only_resources(self):
        results = rows(pilot.EVIDENCE)
        results[0]["cpu_s"] = "1"
        pilot.check_rerun(results, pilot.EVIDENCE)
        results[0]["added_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "changed added_sha256"):
            pilot.check_rerun(results, pilot.EVIDENCE)

    def test_report_totals_and_paired_changes(self):
        data = rows(pilot.EVIDENCE)
        nt, pro = data[::2], data[1::2]

        def totals(group, fields):
            return tuple(sum(int(r[k]) for r in group) for k in fields.split())

        for group in (nt, pro):
            self.assertEqual(totals(group, "match90 match95 low90"), (11163, 4774, 234))
        self.assertEqual(totals(nt, "candidates verified added"), (3425, 2321, 590))
        self.assertEqual(totals(pro, "candidates verified added"), (5165, 2544, 613))
        self.assertEqual(totals(pro, "aa_only aa_verified protein_unique lost_nt"), (1740, 223, 42, 19))
        self.assertEqual(totals(pro, "unique_mm3plus unique_span90 unique_bi90"), (42, 22, 1))
        self.assertEqual(totals(pro, "unique_match90 unique_match95 unique_low90"), (1, 0, 0))
        changes = {n["sample"]: tuple(int(p[k]) - int(n[k]) for k in pilot.SCORES)
                   for n, p in zip(nt, pro) if any(p[k] != n[k] for k in pilot.SCORES)}
        self.assertEqual(changes, {"SRR11214545": (1, 0, 0), "DRR016127": (-1, 0, 0)})
