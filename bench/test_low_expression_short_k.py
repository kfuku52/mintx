"""Focused tests for the frozen short-k comparison, run from the project root."""
import csv
import statistics
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from bench import low_expression_short_k as trial


class TrialTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()

    def test_supported_odd_k_only(self):
        self.assertEqual(list(map(trial.shorter, (17, 19, 23, 25, 31))), [15, 15, 19, 21, 27])
        for k in (0, 13, 15, 22, 33):
            with self.assertRaises(ValueError):
                trial.shorter(k)

    def test_only_candidate_overrides_k(self):
        files = [self.root / name for name in ("R1", "R2", "quant")]
        calls = []

        def timed(argv):
            calls.append(argv)
            argv[argv.index("--report")+1].write_text("k\t21\n")
            return 1, 2, 3

        with patch.object(trial.panel, "timed", timed):
            for tag in trial.retry.MODES:
                trial.assemble("mintx", self.root, files, tag, 21)
        for tag, cmd in zip(trial.retry.MODES, calls, strict=True):
            self.assertEqual(cmd[:13], ["mintx", "assemble", "-1", files[0], "-2", files[1],
                                        "-t", "4", "-o", self.root / (tag+".fa"), "--report",
                                        self.root / (tag+".report"), "--scratch-dir"])
            self.assertEqual(cmd[13:], [self.root] + (["-k", "21"] if tag == "candidate" else []))

    def test_warmup_alternation_and_byte_guard(self):
        fa = self.root / "base.fa"
        fa.write_text(">tx1\nACGT\n")
        row = dict(sample="SRR11214545", sha256=trial.panel.digest(fa), outputs="1", pairs="10", appended="0")
        calls = []
        data = dict(trial.SETTINGS, engine="v3", threads="4", organism="eukaryote", input_records="20",
                    output_records="1", orf_branch_paths="0", input_bases="3000", merged_pairs="0",
                    correction="false", mate_overlap="standard", corrected_bases="0", corrected_reads="0",
                    adapter_clipped_pairs="0", adapter_clipped_bases="0",
                    fragment_storage="disk", fragment_scratch_bytes="50000000")

        def fake(binary, tmp, files, tag, k):
            calls.append((tag, k))
            prefix = ">tx1" if tag == "base" or len(calls) < corrupt else ">tx1 changed"
            (tmp / (tag+".fa")).write_text(prefix+"\nACGT\n")
            return dict(data, k=str(k), syncmer_s=str(k-8), total_ms=str(len(calls))), (len(calls), 1, 4)

        corrupt = 20
        with patch.object(trial, "assemble", fake):
            stats, _ = trial.benchmark(None, self.root, [], row, 0, 25)
            self.assertEqual(calls, [("candidate", 21), ("base", 25), ("base", 25), ("candidate", 21)]*2
                             + [("candidate", 21), ("base", 25)])
            self.assertEqual(stats["candidate_wall_s"], 6.5)
            self.assertEqual(stats["base_wall_s_runs"], "3.000000,6.000000,7.000000,10.000000")
            calls.clear()
            corrupt = 4
            with self.assertRaisesRegex(ValueError, "unstable candidate"):
                trial.benchmark(None, self.root, [], row, 0, 25)
            data["orf_extensions"] = "0"
            with self.assertRaisesRegex(ValueError, "settings"):
                trial.benchmark(None, self.root, [], row, 0, 25)

    def test_inclusive_cutoffs_competition_and_strict_low(self):
        def hit(q, t, qs=180, ts=180, matches=None, length=200):
            block = max(qs, ts)
            if matches is None:
                matches = min(qs, ts)
            return f"{q}\t{length}\t0\t{qs}\t+\t{t}\t{length}\t0\t{ts}\t{matches}\t{block}\t25\n"
        paf = self.root / "q.paf"
        paf.write_text(hit("q", "a", matches=171) + hit("q", "b", 190, 190)*2 + hit("p", "c", 195, 199)
                       + hit("p", "d", 179) + hit("q", "e", 180, 179) + hit("q", "f", matches=170)
                       + hit("tiny", "g", 99, 99, length=100) + hit("q", "z"))
        eligible, low = set("abcdefg"), set("abdefg")
        result = trial.graphs(paf, eligible, low, {"q": "A"*200, "p": "G"*200, "tiny": "C"*100})
        self.assertEqual(result["low90"], {"q": {"a", "b"}})
        self.assertEqual(result["low95"], {"q": {"b"}})
        self.assertEqual(result["match95"], {"q": {"b"}, "p": {"c"}})
        score, _ = trial.panel.score(paf, eligible, low)
        for k, v in score.items():
            self.assertEqual(trial.panel.matching_size(result[k]), v)
        self.assertEqual(score["low90"], 1)

    def test_disjoint_names_rc_duplicates_and_augmenting_path(self):
        records = []
        for seq in ("AACC", "GGTT"):
            fasta = self.root / "arm.fa"
            fasta.write_text(f">tx1\n{seq}\n")
            records.append(trial.sequences(fasta, dict(output_records=1, output_bases=4)))
        stats = trial.compare("low90", {"tx1": {"a", "b"}}, {"tx1": {"a"}}, records)
        self.assertEqual((stats["base_low90"], stats["low90"], stats["union_low90"],
                          stats["dedup_low90"], stats["lost_low90"]), (1, 1, 2, 1, 1))
        records[1]["tx1"] = "AACT"
        stats = trial.compare("match90", {"tx1": {"a", "b"}}, {"tx1": {"a"}}, records)
        self.assertEqual((stats["union90"], stats["dedup90"]), (2, 2))
        stats = trial.compare("low95", {"tx1": {"a"}}, {"tx1": {"a"}}, records)
        self.assertEqual(stats["union_low95"], 1)
        self.assertEqual(trial.compare("match95", {}, {}, records)["union95"], 0)
        with self.assertRaises(ValueError):
            trial.sequences(fasta, dict(output_records=1, output_bases=5))

    def test_frozen_union_screen_and_specificity(self):
        base = dict(k="25", sample="s", edge="0", length="100", covered="90", replicated="90",
                    specific="40", both="25", stage="insufficient", bin="broken", alignment="none")
        rows = [dict(base, target="a"), dict(base, target="b", covered="89"),
                dict(base, target="c", edge="1")]
        frozen = dict(k="25", sample="s", raw_neg=1, positive=1, negative=2, ref_only=0, query_only=0,
                      partial=0, none=1, twice_neg=1, any_unique_neg=1, any_unique2_neg=1,
                      unique_neg=0, unique2_neg=0, exact_neg=0)
        frozen.update({b+"_neg": int(b == "broken") for b in trial.coverage.BINS})

        def load(data):
            return trial.cohorts(data, set("abc"), {"c"}, frozen, {"a": 1})
        self.assertEqual(load(rows), {"a": dict(bin="broken", alignment="none", twice=1, unique=1,
                                                unique2=1, unique90=0, both90=0, exact=0, bridge=1)})
        for bad in (rows + rows[:1], rows[:2], [dict(rows[0], k="21"), *rows[1:]],
                    [dict(rows[0], both="0"), *rows[1:]]):
            with self.assertRaises(ValueError):
                load(bad)

    def test_no_double_counting_competition_or_unscreened_gains(self):
        old = {"a": "competition", "b": "matched", "c": "matched"}
        new = {"a": "matched", "b": "competition", "d": "competition", "e": "matched"}
        screen = {"d": dict(bin="ratio", alignment="partial", unique2=1),
                  "f": dict(bin="intact", alignment="none")}
        stats, rows = trial.changes("s", screen, [old, new], [set(), {"d"}], [{}, {}])
        self.assertEqual((stats["lost_low_edges"], stats["gained_screen"], stats["matched_screen"],
                          stats["gained_ratio"], stats["strict_screen"]), (1, 1, 0, 1, 1))
        self.assertEqual(Counter(r["change"] for r in rows), dict(held=2, loss=1, gain=2, miss=1))
        with self.assertRaises(ValueError):
            trial.changes("s", {"a": {}}, [old, new], [set(), set()], [{}, {}])


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class EvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.summary = table(trial.COVERAGE.with_name("v3_low_expression_short_k.tsv"))
        cls.coverage = {r["sample"]: r for r in table(trial.COVERAGE)}
        cls.branch = {r["sample"]: r for r in table(trial.exact.FROZEN) if r["mode"] == "branch"}

    def test_modes_and_measurement_series(self):
        self.assertEqual(len(self.summary), 15)
        self.assertEqual([r["sample"] for r in self.summary], list(self.branch))
        for i, r in enumerate(self.summary):
            sample = r["sample"]
            with self.subTest(sample=sample):
                for k in ("sha256", "outputs", "match90", "match95", "low90"):
                    self.assertEqual(r["base_" + k], self.branch[sample][k])
                self.assertEqual(r["base_k"], self.coverage[sample]["k"])
                self.assertEqual(int(r["k"]), int(r["base_k"])-4)
                self.assertRegex(r["candidate_sha256"], r"^[0-9a-f]{64}$")
                self.assertEqual(int(r["repeats"]), 4 if sample in trial.retry.REPEAT else 1)
                self.assertEqual(r["first"], trial.retry.order(i, 0)[0])
                for tag in trial.retry.MODES:
                    for metric in ("wall_s", "cpu_s", "rss_mib"):
                        k = f"{tag}_{metric}"
                        runs = list(map(float, r[k+"_runs"].split(",")))
                        self.assertEqual(len(runs), int(r["repeats"]))
                        self.assertGreater(min(runs), 0)
                        self.assertAlmostEqual(float(r[k]), statistics.median(runs), delta=1.01e-6)
                for prefix in ("base_", ""):
                    self.assertEqual(int(r[prefix+"syncmer_s"]), int(r[prefix+"k"])-8)
                    self.assertEqual(int(r[prefix+"min_len"]), 150)
                    self.assertEqual(r[prefix+"fragment_storage"] == "disk",
                                     int(r[prefix+"fragment_scratch_bytes"]) > 0)

    def test_recovery_and_union_bounds(self):
        for r in self.summary:
            for metric in trial.METRICS:
                suffix = metric[5:] if metric.startswith("match") else "_"+metric
                old, new, gained, lost, pooled, reduced = (
                    int(r[k+suffix]) for k in ("base_hits", "hits", "gained", "lost", "union", "dedup"))
                self.assertEqual(old-lost+gained, new)
                self.assertLessEqual(lost, old)
                self.assertLessEqual(pooled, old+gained)
                self.assertLessEqual(reduced, pooled)
                for prefix, hits in (("base_", old), ("", new)):
                    matches = int(r[prefix+metric])
                    self.assertLessEqual(matches, min(hits, pooled))
                    if metric.startswith("match"):
                        n = int(r[prefix+"outputs"])
                        self.assertAlmostEqual(float(r[prefix+"precision"+suffix]), matches/n, places=8)
                        self.assertAlmostEqual(float(r[prefix+"f1_"+suffix]),
                                               2*matches/(n+int(r["eligible"])), places=8)
            self.assertEqual(int(r["base_low90"])+int(r["gained_assigned"])-int(r["lost_assigned"]),
                             int(r["low90"]))
            self.assertEqual(r["lost_low_edges"], r["lost_low90"])
            self.assertEqual(r["base_hits_low90"], self.coverage[r["sample"]]["positive"])
            self.assertLessEqual(int(r["shared_sequences"]), min(int(r["base_outputs"]), int(r["outputs"])))

    def test_changed_targets_and_frozen_bins(self):
        rows = table(trial.COVERAGE.with_name("v3_low_expression_short_k_targets.tsv"))
        self.assertEqual(len({(r["sample"], r["target"]) for r in rows}), len(rows))
        self.assertTrue({r["sample"] for r in rows} <= self.coverage.keys())
        for d in rows:
            self.assertIn(d["change"], ("gain", "loss"))
            self.assertEqual(d["base90"] == ".", d["change"] == "gain")
            self.assertEqual(d["short90"] == ".", d["change"] == "loss")
            for tag, col in (("base", "base90"), ("short", "short90")):
                if d[col] != ".":
                    q, qc, tc = d[tag+"_hit"].split(":")
                    self.assertTrue(q.startswith("tx"))
                    self.assertGreaterEqual(min(float(qc), float(tc)), .9)
        for r in self.summary:
            sample = r["sample"]
            selected = [d for d in rows if d["sample"] == sample]
            screened = [d for d in selected if d["bin"] != "."]
            self.assertTrue(all(d["change"] == "gain" for d in screened))
            self.assertEqual(sum(d["change"] == "loss" for d in selected), int(r["lost_low_edges"]))
            self.assertEqual(sum(d["change"] == "gain" for d in selected), int(r["gained_low90"]))
            self.assertEqual(len(screened), int(r["gained_screen"]))
            self.assertEqual(sum(d["short90"] == "matched" for d in screened), int(r["matched_screen"]))
            self.assertEqual(sum(int(d["short95"]) for d in screened), int(r["strict_screen"]))
            self.assertEqual(r["screen"], self.coverage[sample]["raw_neg"])
            for group in (trial.coverage.BINS, ("ref_only", "query_only", "partial", "none")):
                self.assertEqual(sum(int(r["screen_"+k]) for k in group), int(r["screen"]))
                self.assertEqual(sum(int(r["gained_"+k]) for k in group), len(screened))
                for k in group:
                    self.assertEqual(int(r["gained_"+k]), sum(k in (d["bin"], d["alignment"]) for d in screened))
            for k in ("twice", "unique", "unique2", "unique90", "both90", "bridge", "exact"):
                self.assertEqual(int(r["gained_"+k]), sum(int(d[k]) for d in screened))
                self.assertLessEqual(int(r["gained_"+k]), int(r["screen_"+k]))


if __name__ == "__main__":
    unittest.main()
