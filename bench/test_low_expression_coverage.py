"""Focused checks from the project root: python3 -BS -m unittest bench.test_low_expression_coverage."""

from collections import Counter
import csv
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

from bench import low_expression_coverage as audit
from bench.exact_graph_paths import reverse


class UnionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.work.cleanup)
        cls.root = Path(cls.work.name)
        cls.binary = cls.root / "raw"
        audit.exact.run("rustc", "--edition=2021", "-O", "bench/low_expression_attrition.rs",
                        "-o", cls.binary)
        cls.seq = "".join(random.Random(25).choices("ACGT", k=200))

    def scan(self, seq, pairs, k=25, other=()):
        mates = [self.root / f"{i}.fq.gz" for i in range(2)]
        for i, path in enumerate(mates):
            with gzip.open(path, "wt") as out:
                for j, pair in enumerate(pairs):
                    mate = pair[i]
                    out.write(f"@pair{j}\n{mate}\n+\n{'I' * len(mate)}\n")
        low = self.root / "low"
        low.write_text(f"target\t{seq}\n")
        catalog = self.root / "catalog"
        catalog.write_text("\n".join([seq, *other]) + "\n")
        cmd = [self.binary, str(k), str(len(pairs)), *mates, low, catalog, "--coverage"]
        text = subprocess.check_output(cmd, text=True)
        row, = csv.DictReader(text.splitlines(), delimiter="\t")
        return {k: int(v) for k, v in row.items() if v.isdecimal()}

    def test_unobserved_windows_do_not_imply_uncovered_bases(self):
        for start, expected in [(90, 200), (100, 200), (101, 199), (120, 180), (121, 179)]:
            with self.subTest(start=start):
                r = self.scan(self.seq, [(self.seq[:100], reverse(self.seq[start:]))])
                self.assertEqual((r["covered"], r["holes"], r["max_gap"]),
                                 (expected, int(start > 100), 200 - expected))
                self.assertEqual(r["raw"], max(100, 200 - start))
                self.assertEqual(r["replicated"], 0)
                self.assertEqual(audit.passes(r), expected >= 180)

    def test_ambiguity_and_terminal_clipping(self):
        seq = self.seq
        r = self.scan(seq, [(seq[6:66] + "N" + seq[67:120], seq[126:194])])
        self.assertEqual((r["covered"], r["holes"], r["max_gap"]), (181, 2, 6))
        r = self.scan(seq, [("N" * 30, seq[:24])])
        self.assertEqual((r["covered"], r["holes"], r["max_gap"]), (0, 0, 0))

    def test_exact_run_can_have_another_island_beyond_a_gap(self):
        seq = "".join(random.Random(14).choices("ACGT", k=400))
        r = self.scan(seq, [(seq[:360], seq[370:])])
        self.assertTrue(audit.exact.stages.passes(r, "raw"))
        self.assertEqual((r["raw"], r["covered"], r["holes"], r["max_gap"]),
                         (360, 390, 1, 10))

    def test_distinct_pairs_and_catalog_copies(self):
        s = self.seq[:70]
        seq = s + "N" + reverse(s)
        for pairs, twice in [([(s + s, reverse(s))], 0), ([(s, s), (reverse(s), "N")], 140)]:
            r = self.scan(seq, pairs)
            self.assertEqual((r["covered"], r["replicated"], r["specific"], r["both"]),
                             (140, twice, 0, 0))
        r = self.scan(s, [(s, reverse(s)), (s[:50], "N")], other=[reverse(s[40:])])
        # Last unique start is 39, so unique bases extend to 39+25.
        self.assertEqual((r["covered"], r["replicated"], r["specific"], r["both"]),
                         (70, 50, 64, 50))

    def test_against_sets_of_bases_at_each_panel_k(self):
        s = self.seq
        other = [reverse(s[23:90]), "A" * 40]
        pairs = [(s[5:63], reverse(s[37:127])), (s[25:97], s[139:190]), (s[146:], "N")]
        for k in (23, 25, 31):
            def words(seq):
                for i in range(len(seq) - k + 1):
                    w = seq[i:i+k]
                    yield min(w, reverse(w))

            copies = Counter(w for ref in [s, *other] for w in words(ref))
            depth = Counter(w for a, b in pairs for w in set(words(a)) | set(words(b)))
            r = self.scan(s, pairs, k, other)
            for field, min_pairs, unique in (("covered", 1, False), ("replicated", 2, False),
                                             ("specific", 1, True), ("both", 2, True)):
                bases = {p for i, w in enumerate(words(s))
                         if depth[w] >= min_pairs and (not unique or copies[w] == 1)
                         for p in range(i, i + k)}
                self.assertEqual(r[field], len(bases), (field, k))


class GraphTests(unittest.TestCase):
    def test_census_observes_without_rescuing(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve()
            source = audit.exact.prepare_probe(root)
            # The actual simplify() call also runs the exact probe's fraction hook.
            (source / "crates/mintx-v3/watch").touch()
            result = subprocess.run(
                ["cargo", "test", "--quiet", "--locked", "--offline", "-j4", "-p", "mintx-v3",
                 "--lib", "paths::probe::coverage::tests"], cwd=source, text=True,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                env=dict(os.environ, CARGO_TARGET_DIR=str(root / "target")))
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertIn("1 passed", result.stdout)

    def test_missing_step_breaks_chain_even_at_full_base_union(self):
        coords = list(range(0, 176, 5))
        intact = "1" * 35
        broken = "1" * 17 + "0" + "1" * 17
        sparse = "1" * 17 + "0" * 18
        for masks, expected in [([intact] * 3, "intact"), ([broken] * 3, "broken"),
                                ([sparse] * 3, "sparse"), ([intact, broken, broken], "ratio"),
                                ([intact, intact, broken], "later")]:
            r = dict(length=200)
            links = [["85", "25+", "26-", "2", "0", "0"]] if masks[2] == broken else []
            cuts = "85:1:25:0:0:" if expected == "ratio" else ""
            audit.graph_row(r, 25, coords, masks, cuts, links)
            self.assertEqual(r["bin"], expected)
            if links:
                self.assertEqual((r["simplified_bases"], r["simplified_chain"],
                                  r["simplified_runs"], r["unused2"]), (200, 110, 2, 1))
        self.assertEqual(audit.measure([0, 4, 36, 40], "1x1", 25, 65)["bases"], 58)
        r = dict(length=60)
        audit.graph_row(r, 25, [0, 30], ["x"] * 3, "", [])
        self.assertEqual(r["bin"], "unknown")

    def test_missing_shifted_or_non_monotone_data_fail(self):
        for masks, cuts, err in [(["01", "11", "10"], "", "gained"),
                                 (["11", "10", "10"], "", "nominations"),
                                 (["11", "11", "1"], "", "grid")]:
            with self.assertRaisesRegex(ValueError, err):
                audit.graph_row(dict(length=40), 25, [0, 5, 10], masks, cuts, [])
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            (tmp / "coverage.links").touch()
            for stage in audit.SNAPS:
                (tmp / f"coverage.{stage}").write_text("a\t0,5\t1\t\n")
            (tmp / "coverage.simplified").write_text("a\t0,4\t1\t\n")
            with self.assertRaisesRegex(ValueError, "coordinates"):
                audit.graphs(tmp, [dict(target="a", edge=True)], 25)

    def test_partner_elsewhere_does_not_make_a_reference_pair(self):
        for mates in ("", "15"):
            r = dict(length=50)
            cuts = f"5:2:60:1:1:{mates},15:3:90:1:1:"
            links = [["5", "3+", "3-", "8", "0", "0"], ["15", "3+", "4+", "2", "1", "1"]]
            audit.graph_row(r, 25, [0, 5, 10, 15, 20, 25], ["11111", "10101", "10101"],
                            cuts, links)
            self.assertEqual((r["touch"], r["nearby"], r["link2"], r["unused2"]),
                             (2, int(bool(mates)), 1, 0))


class ControlTests(unittest.TestCase):
    def test_one_record_must_meet_both_thresholds(self):
        rows = [dict(target=t, edge=(t == "a"), length=200) for t in "abcde"]
        with tempfile.TemporaryDirectory() as d:
            paf = Path(d) / "out"
            paf.write_text("q1\t200\t0\t180\t-\ta\t200\t0\t180\t171\t180\t0\ttp:A:S\n"
                           "q2\t220\t0\t185\t+\tb\t200\t0\t185\t185\t185\t1\n"
                           "q3\t170\t0\t170\t+\tb\t200\t0\t170\t170\t170\t1\n"
                           "q4\t170\t0\t170\t+\tc\t200\t0\t170\t170\t170\t1\n"
                           "q5\t200\t0\t160\t+\td\t200\t0\t160\t160\t160\t1\n"
                           "q6\t200\t0\t200\t+\te\t200\t0\t200\t189\t200\t1\n"
                           "q7\t99\t0\t99\t+\te\t200\t0\t99\t99\t99\t1\n")
            audit.alignments(paf, rows)
            self.assertEqual([r["alignment"] for r in rows],
                             ["edge", "ref_only", "query_only", "partial", "none"])
            self.assertEqual(rows[1]["record"], "q2:185/220:185/200")
            rows[1]["edge"] = True
            with self.assertRaisesRegex(ValueError, "edge flags"):
                audit.alignments(paf, rows)

    def test_competition_in_positive_controls_and_inclusive_rounding(self):
        base = dict(length=101, covered=91, replicated=90, specific=91, both=90, raw=65, twice=40,
                    holes=1, max_gap=4, weak=0, touch=0, nearby=0, link2=0, unused2=0, bin="broken",
                    built_bases=91, fraction_bases=91, simplified_bases=91, alignment="none")
        rows = [dict(base, target=t, edge=t in "ab") for t in "abcd"]
        rows[0]["replicated"] = 91
        rows[1]["covered"] = rows[1]["specific"] = 90
        stats = dict(sample="s", species="sp", k=25, low=4, matched=1, competition=1)
        result = audit.summarize(stats, rows)
        self.assertEqual([result[k] for k in ("positive", "negative", "raw_pos", "raw_neg",
                                              "twice_pos", "twice_neg", "gap0_pos", "gap5_pos",
                                              "exact_neg", "unique_neg", "broken_neg")],
                         [2, 2, 1, 2, 1, 0, 0, 1, 0, 2, 2])
        with self.assertRaisesRegex(ValueError, "cohort"):
            audit.summarize(stats, rows[:3] + [rows[2]])
        with self.assertRaisesRegex(ValueError, "cohort"):
            audit.summarize(dict(stats, competition=0), rows)


class EvidenceTests(unittest.TestCase):
    @staticmethod
    def read(table):
        with Path(f"docs/evidence/v3_low_expression_{table}.tsv").open() as source:
            return list(csv.DictReader(source, delimiter="\t"))

    def test_exact_rows_must_match_bytes(self):
        stats = self.read("attrition")[0]
        rows = [r for r in self.read("supported") if r["sample"] == stats["sample"]]
        audit.verify_exact(stats, rows)
        with self.assertRaisesRegex(ValueError, "exact attrition"):
            audit.verify_exact(dict(stats, matched="0" + stats["matched"]), rows)
        with self.assertRaisesRegex(ValueError, "exact supported"):
            audit.verify_exact(stats, rows[::-1])

    def test_panel_partitions(self):
        data = self.read("coverage")
        exact = self.read("attrition")
        self.assertEqual(len(data), 15)
        for current, original in zip(data, exact, strict=True):
            for field in ("sample", "species", "low", "k", "base_sha256"):
                self.assertEqual(current[field], original[field])
            r = {k: int(v) for k, v in current.items() if v.isdecimal()}
            self.assertEqual(r["positive"], int(original["matched"]) + int(original["competition"]))
            self.assertEqual(r["positive"] + r["negative"], r["low"])
            self.assertEqual(r["exact_pos"], int(original["edge_raw90"]))
            self.assertEqual(r["exact_neg"], int(original["raw90"]))
            self.assertEqual(r["raw_neg"], sum(r[k] for k in ("ref_only", "query_only", "partial", "none")))
            self.assertTrue(r["graph_paired"] <= r["graph_varied"] <= r["graph_weak"])
            for tag in ("pos", "neg"):
                x = {k[:-4]: v for k, v in r.items() if k.endswith("_" + tag)}
                self.assertEqual(x["raw"], sum(x[b] for b in audit.BINS))
                self.assertLessEqual(x["exact"], x["raw"])
                self.assertTrue(x["gap0"] <= x["gap5"] <= x["gapk"]
                                <= x["raw"] <= r["positive" if tag == "pos" else "negative"])
                self.assertTrue(x["unique2"] <= x["unique"] <= x["any_unique"] <= x["raw"])
                self.assertTrue(x["unique2"] <= x["any_unique2"] <= x["any_unique"])
                self.assertTrue(x["unique2"] <= x["twice"] <= x["raw"])
                self.assertTrue(x["nearby"] <= x["touch"] <= x["weak"] <= x["raw"])
                self.assertTrue(x["unused2"] <= x["link2"] <= x["raw"])
                self.assertTrue(x["intact"] <= x["simplified"] <= x["fraction"] <= x["built"] <= x["raw"])


if __name__ == "__main__":
    unittest.main()
