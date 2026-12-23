"""Run from the project root with python3 -BS -m unittest bench.test_low_expression_attrition."""

from collections import Counter
import csv
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

from bench import low_expression_attrition as audit
from bench import low_expression_stages as stages
from bench.exact_graph_paths import reverse


def target(name, length=200, raw=180, **kw):
    values = dict(target=name, length=length, raw=raw, twice=0, unique=0, unique2=0,
                  edge=False, filtered_hit=".", filtered=0, **dict.fromkeys(stages.STAGES, raw))
    values.update(kw)
    return values


class PartitionTests(unittest.TestCase):
    def test_first_loss_and_contradiction(self):
        self.assertEqual(stages.classify(target("a", raw=179)), "insufficient")
        for index, gate in enumerate(("construction", "simplification", "simplification",
                                      "simplification", "simplification", "path", "output")):
            obs = dict.fromkeys(stages.STAGES[index:], 179)
            self.assertEqual(stages.classify(target("b", **obs)), gate)
        self.assertEqual(stages.classify(target("c", built=179)), "unresolved")
        self.assertEqual(stages.classify(target("d", filtered_hit="filtered_depth_1")), "unresolved")
        self.assertEqual(stages.classify(target("e", filtered=181, filtered_hit="q", final=0)), "output")

    def test_coverage_rounds_up_and_has_a_floor(self):
        for pct in (80, 85, 90, 95):
            need = (201 * pct + 99) // 100
            self.assertFalse(stages.passes(target("x", 201, need - 1), "raw", pct))
            self.assertTrue(stages.passes(target("x", 201, need), "raw", pct))
        self.assertFalse(stages.passes(target("x", 110, 99), "raw"))
        self.assertTrue(stages.passes(target("x", 110, 100), "raw"))

    def test_one_output_two_low_edges_only_one_slot(self):
        with tempfile.TemporaryDirectory() as d:
            quant = Path(d) / "quant"
            quant.write_text("Name\tTPM\na\t1\nb\t4.99\nc\t5\nd\t2\ne\t3\n")
            eligible, low = audit.panel.expression_groups(quant)
            paf = Path(d) / "test.paf"
            paf.write_text("".join(
                f"q\t200\t0\t180\t-\t{t}\t200\t0\t180\t171\t180\t0\ttp:A:S\n" for t in "abac"
            ) + "q2\t200\t0\t179\t+\td\t200\t0\t180\t179\t180\t60\n"
                "q3\t200\t0\t180\t+\te\t200\t0\t180\t170\t180\t60\n")
            scores, hits = audit.panel.score(paf, eligible, low)
        self.assertEqual((scores["low90"], hits["low90"]), (1, {"a", "b"}))
        rows = [target(t, edge=t in hits["low90"], raw=179 if t == "d" else 180) for t in "abde"]
        stats = dict(low=4, matched=1, competition=1)
        out = stages.summarize(stats, rows)
        self.assertEqual([out[k] for k in ("matched", "competition", "insufficient", "output")],
                         [1, 1, 1, 1])
        with self.assertRaises(ValueError):
            stages.summarize(stats, rows[:3] + [rows[2]])
        with self.assertRaises(ValueError):
            stages.summarize(dict(stats, competition=0), rows)

    def test_individually_optional_ids_cannot_all_be_dropped(self):
        rows = [target(t, edge=True) for t in "abcde"]
        stages.assign_edges(rows, {"q": set("ab"), "r": set("cd"), "s": {"e"}}, 3)
        self.assertEqual([r["target"] for r in rows if r["assignment"] == "competition"], ["a", "c"])
        self.assertEqual([r["can_lose"] for r in rows], [1, 1, 1, 1, 0])

    def test_revisit_and_missing_adjacency_are_independent(self):
        walk = stages.witness(["5+:25:5:0:0:0:1:0:0", "7-:14:4:2:3:0:1:0:0",
                               "5-:25:5:1:0:1:1:0:1"])
        self.assertEqual((walk["repeat"], walk["unused_nodes"], walk["unused_links"],
                          walk["min_link"]), (1, 0, 1, 1))
        self.assertEqual(stages.witness([])["min_link"], ".")

    def test_rejected_and_emitted_spans_are_checked_separately(self):
        a, b = "ACG" * 60, "TAC" * 60
        refs = {"a": a + "G" * 20, "b": b + "T" * 20}
        watched = {name: target(name) for name in refs}
        report = {f"filtered_{k}_records": str(int(k == "depth")) for k in stages.FILTERS}
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            (tmp / "base.fa").write_text(f">tx2\n{reverse('AA' + b)}\n")
            (tmp / "filtered.fa").write_text(f">filtered_depth_1 reason=depth\n{a}\n")
            (tmp / "linear").write_text(
                "a walk 0 180 0 0 180 0\na depth 1 180 0 0 180 0\n"
                "b coding 0 180 0 2 182 1\nb final 2 180 0 2 182 1\n")
            stages.linear(tmp, watched, refs, report)
            self.assertEqual([watched["a"][k] for k in ("proposal", "filtered", "final")],
                             [180, 180, 0])
            self.assertEqual([watched["b"][k] for k in ("proposal", "filtered", "final", "exact_tx")],
                             [180, 0, 180, "tx2"])
            (tmp / "filtered.fa").write_text(f">filtered_depth_1\n{b}\n")
            with self.assertRaisesRegex(ValueError, "span"):
                stages.linear(tmp, watched, refs, report)

    def test_no_silent_drop_of_missing_snapshots(self):
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            (tmp / "built").write_text("a 180 0 0 .\n")
            (tmp / "fraction").write_text("")
            with self.assertRaisesRegex(ValueError, "incomplete fraction"):
                stages.graphs(tmp, {"a": target("a")})

    def test_release_bytes_counts_and_flags(self):
        with tempfile.TemporaryDirectory() as d:
            fasta = Path(d) / "base"
            fasta.write_bytes(b">tx1\nACGT\n")
            expected = dict(pairs="3", outputs="1", appended="0", sha256=audit.panel.digest(fasta))
            report = dict(engine="v3", organism="eukaryote", threads="4", input_records="6",
                          orf_branch_paths="0", output_records="1")
            self.assertEqual(audit.check_release(fasta, report, expected), expected["sha256"])
            for change in ({"output_records": "2"}, {"orf_extensions": "0"},
                           {"orf_branch_paths": "1"}, {"input_records": "4"}):
                with self.assertRaises(ValueError):
                    audit.check_release(fasta, dict(report, **change), expected)
            fasta.write_bytes(b">tx1\nACGT\r\n")
            with self.assertRaises(ValueError):
                audit.check_release(fasta, report, expected)


class ReadTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.work.cleanup)
        cls.root = Path(cls.work.name)
        cls.binary = cls.root / "raw"
        audit.run("rustc", "--edition=2021", "-O", "bench/low_expression_attrition.rs",
                  "-o", cls.binary)
        cls.seq = "".join(random.Random(3).choices("ACGT", k=150))

    def scan(self, refs, pairs, catalog=None):
        files = [self.root / f"r{i}.fq.gz" for i in range(2)]
        for i, path in enumerate(files):
            with gzip.open(path, "wt") as out:
                for j, pair in enumerate(pairs):
                    seq = pair[i]
                    out.write(f"@{j}\n{seq}\n+\n{'I' * len(seq)}\n")
        low = self.root / "low"
        low.write_text("".join(f"{key}\t{seq}\n" for key, seq in refs.items()))
        arg = "--crossings"
        if catalog is not None:
            arg = self.root / "catalog"
            arg.write_text("\n".join(catalog) + "\n")
        lines = subprocess.check_output([self.binary, "15", str(len(pairs)), *files, low, arg],
                                        text=True).splitlines()
        if catalog is None:
            return dict(line.split() for line in lines)
        return list(csv.DictReader(lines, delimiter="\t"))

    def test_ambiguity_and_an_unseen_window_break_the_interval(self):
        s = self.seq
        for pair, length in [((s[:70] + "N" + s[71:], "N"), 79),
                             ((s[:90], s[77:]), 90), ((s[:90], reverse(s[76:])), 150)]:
            row, = self.scan({"a": s}, [pair], [s])
            self.assertEqual(int(row["raw"]), length)
            self.assertEqual(int(row["twice"]), 0)

    def test_repeats_and_distinct_pairs(self):
        s = self.seq
        copies = [(s, reverse(s)), (reverse(s), "N")]
        for catalog, n in [([s], 136), ([s, reverse(s)], 0), ([s + "N" + s], 0)]:
            row, = self.scan({"a": s}, copies, catalog)
            self.assertEqual((row["twice"], row["unique"], row["unique2"]),
                             ("150", str(n), str(n)))
        row, = self.scan({"a": s}, copies[:1], [s])
        self.assertEqual((row["unique2"], row["min_pairs"]), ("0", "1"))

    def test_crossing_needs_an_entire_word_in_one_read(self):
        s = self.seq[:21]
        queries = {"both": s, "short": s[:17]}
        self.assertEqual(self.scan(queries, [(s[:17], s[2:])]), {"both": "0", "short": "1"})
        self.assertEqual(self.scan(queries, [(s, reverse(s)), (reverse(s), "N")]),
                         {"both": "2", "short": "2"})


class GraphTests(unittest.TestCase):
    def test_sparse_and_compact_walks(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve()
            source = audit.prepare_probe(root)
            out = subprocess.check_output(
                ["cargo", "test", "--quiet", "--locked", "--offline", "-j4", "-p", "mintx-v3",
                 "--lib", "paths::probe::tests"], cwd=source, text=True,
                env=dict(os.environ, CARGO_TARGET_DIR=str(root / "target")))
            self.assertIn("2 passed", out)


class EvidenceTests(unittest.TestCase):
    @staticmethod
    def rows(path):
        with path.open() as src:
            return list(csv.DictReader(src, delimiter="\t"))

    def test_frozen_counts_hashes_and_disjoint_partition(self):
        refs = {r["sample"]: r for r in self.rows(audit.FROZEN) if r["mode"] == "branch"}
        base = Path("docs/evidence")
        summary = self.rows(base / "v3_low_expression_attrition.tsv")
        detail = self.rows(base / "v3_low_expression_supported.tsv")
        self.assertEqual(len(summary), 15)
        self.assertEqual({r["sample"] for r in summary}, refs.keys())
        self.assertEqual(len(detail), len({(r["sample"], r["target"]) for r in detail}))
        by_stage = Counter((r["sample"], r["stage"]) for r in detail)
        for r in detail:
            self.assertGreaterEqual(int(r["raw"]), 100)
            self.assertGreaterEqual(10 * int(r["raw"]), 9 * int(r["length"]))
            self.assertIn(r["stage"], stages.GATES)
            self.assertTrue(0 <= int(r["unique2"]) <= int(r["unique"]))
            observed = {k: int(r[k]) for k in (*stages.STAGES, "length", "raw", "filtered")}
            observed.update(edge=False, filtered_hit=r["filtered_hit"])
            self.assertEqual(stages.classify(observed), r["stage"])
        for row in summary:
            sample = row["sample"]
            for field, key in (("low", "low_eligible"), ("matched", "low90"),
                               ("base_sha256", "sha256"), ("outputs", "outputs"),
                               ("appended", "appended"), ("inputs_sha256", "inputs_sha256")):
                self.assertEqual(row[field], refs[sample][key])
            for k in stages.GATES:
                self.assertEqual(int(row[k]), by_stage[sample, k])
            self.assertEqual(sum(int(row[k]) for k in stages.GATES), int(row["raw90"]))
            self.assertEqual(int(row["low"]), sum(int(row[k]) for k in
                             ("matched", "competition", "insufficient", "raw90")))
        self.assertEqual([sum(int(r[k]) for r in summary) for k in
                          ("low", "matched", "competition", "raw90")], [62454, 233, 3, 27])


if __name__ == "__main__":
    unittest.main()
