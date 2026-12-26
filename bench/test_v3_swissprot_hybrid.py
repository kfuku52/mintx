"""Offline fixtures for the fixed hybrid rule, query boundary and accounting."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import v3_swissprot_hybrid as study
import v3_swissprot_hybrid_guard as guard
import v3_swissprot_hybrid_report as report
from v3_swissprot_hybrid import policy, read


class Shortlist(unittest.TestCase):
    def setUp(self):
        self.groups = dict(a="a", x="a", b="b", y="b")
        self.full = {k: (1000, b"") for k in self.groups}
        self.orfs = dict(a={1, 2}, x={1, 2, 3}, b={4}, y={4, 5})
        self.lengths = {1: 30, 2: 200, 3: 150, 4: 40, 5: 60}
        self.seeds = dict(a={1, 2, 3, 4}, x={1, 2, 3, 4, 5}, b={6}, y={6, 7})
        self.peptides = {q: bytes([q])*n for q, n in self.lengths.items()}

    def plan(self):
        return policy.shortlist(self.full, self.groups, self.orfs, self.lengths,
                                self.seeds, self.peptides)

    def test_matched_paths_and_unsupported(self):
        plan = self.plan()
        self.assertEqual(policy.requests(plan), {5})
        for mode in ("confident", "hybrid"):
            self.assertEqual(policy.decide(plan, mode, {})["swaps"], {"a": "x"})
        all_swaps = policy.decide(plan, "unverified", {})["swaps"]
        self.assertEqual(all_swaps, {"a": "x", "b": "y"})
        self.assertEqual(policy.decide(plan, "hybrid", {5: ((), "P")})["swaps"], all_swaps)
        with self.assertRaises(ValueError):
            policy.decide(plan, "hybrid", {3: ((), "P")})

    def test_local_short_and_multi_orf_protection(self):
        self.orfs["x"].remove(1)
        self.orfs["b"].add(1)  # another representative cannot discharge a local loss
        self.orfs["y"].add(1)
        self.assertEqual(policy.requests(self.plan()), {5})
        self.assertEqual(self.plan()["eligible"], 1)
        self.peptides[3] = bytes([1])*27 + bytes([3])*123
        plan = self.plan()
        self.assertEqual(policy.requests(plan), {1, 3, 5})
        hits = {1: ((), "old"), 3: ((), "new")}
        self.assertEqual(policy.decide(plan, "hybrid", hits)["swaps"], {})
        self.orfs["x"].remove(2)
        self.assertEqual(self.plan()["eligible"], 1)

    def test_context_and_shared_words(self):
        self.full["x"] = (949, b"")
        self.assertEqual(self.plan()["eligible"], 1)
        self.full["x"] = (950, b"")
        self.assertEqual(policy.requests(self.plan()), {3, 5})
        self.seeds["x"].add(6)
        self.assertEqual(self.plan()["eligible"], 1)
        self.seeds["x"] = {1, 2, 5}
        self.assertEqual(self.plan()["eligible"], 1)

    def test_conflicts_reserved_before_search(self):
        self.seeds["y"].add(5)
        self.assertFalse(policy.requests(self.plan()))
        self.seeds["y"].remove(5)
        self.orfs["y"].add(3)
        self.assertFalse(policy.requests(self.plan()))
        self.orfs["x"].add(4)  # already represented
        self.assertEqual(self.plan()["eligible"], 1)

    def test_subject_collision(self):
        self.full["x"] = (990, b"")
        plan = self.plan()
        result = policy.decide(plan, "hybrid", {q: ((), "P") for q in (3, 5)})
        self.assertEqual(result["swaps"], {"a": "x"})
        self.assertEqual(result["review"][1]["reason"], "repeat_subject")


class Files(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root/"reduced").mkdir()

    def test_no_search_for_empty_shortlist(self):
        (self.root/"query.faa").write_bytes(b">q1\nMMMM\n")
        plan = dict(proposals=[], lengths={})
        policy.reduce_queries(self.root, plan)
        with patch.object(study, "timed", side_effect=AssertionError):
            self.assertIsNone(study.search(self.root, self.root/"reduced"))
        self.assertEqual(study.verify_queries(self.root, plan), (1, 0))

    def test_reduced_hits_only_and_exact_record_output(self):
        root = self.root
        a, b = b">old\nAAA\nAAA\n", b">new original\nCCCCCC\n"
        (root/"full.fa").write_bytes(a+b)
        (root/"rep.fa").write_bytes(a)
        (root/"map.tsv").write_text("transcript\trepresentative\tlength\nold\told\t6\nnew\told\t6\n")
        (root/"query.faa").write_bytes(b">q1\nM\n>q2\n"+b"M"*60+b"\n")
        plan = dict(proposals=[dict(old="old", new="new", confident=False, drivers=[2], lost=[])],
                    lengths={"2": 60})
        study.save(root/"plan.json", plan)
        policy.run(root, root, "reduce")
        self.assertEqual(study.verify_queries(root, plan), (2, 1))
        (root/"hits.tsv").write_text("invalid broad hits\n")
        hit = "q2\tsp|A|B\t40\t80\t90\t1e-5\t80\tName OS=Example OX=1\n"
        (root/"reduced/hits.tsv").write_text(hit)
        policy.run(root, root, "hybrid")
        self.assertEqual(read(root/"hybrid.json")["swaps"], {"old": "new"})
        self.assertEqual((root/"hybrid.fa").read_bytes(), b)
        (root/"reduced/query.faa").write_bytes((root/"query.faa").read_bytes())
        with self.assertRaises(ValueError):
            study.verify_queries(root, plan)

    def test_costs_charge_shared_stages_once(self):
        times = {k: dict(seconds=v, cpu_seconds=2*v, rss_bytes=3*v)
                 for v, k in enumerate(("extract", "plan", "reduce", "reduced", "broad", *study.MODES), 1)}
        trials = dict(first=times, warm=times)
        for mode, expected in zip(study.MODES, [7, 13, 11, 12, 20], strict=True):
            costs = report.costs(mode, trials)
            self.assertEqual(costs["warm_s"], expected)
            self.assertEqual(costs["first_cpu_s"], 2*expected)


class Guard(unittest.TestCase):
    dna = b"ATG" + b"A"*177

    @staticmethod
    def record(seq):
        return len(seq), b"id header\n"+seq[:85]+b"\n"+seq[85:]+b"\n"

    def test_strands_boundary_and_all_occurrences(self):
        groups = dict(a="a", x="a", b="b")
        full = dict(a=self.record(self.dna), x=self.record(b"G"*180+self.dna))
        rows = [("x", 1, 0, 180, "+"), ("x", 1, 180, 360, "+"), ("b", 2, 2, 182, "-")]
        for mismatches in (9, 10):
            # Reverse complement with flanks and an invariant singleton competitor.
            full["b"] = self.record(b"CC"+b"G"*mismatches+b"T"*(177-mismatches)+b"CATG")
            hits = guard.vetoes(full, groups, {"a": "x"}, rows)
            if mismatches == 9:
                self.assertEqual(hits["a"], dict(driver=rows[1], other=rows[2], mismatches=9))
            else:
                self.assertEqual(hits, {})
        with self.assertRaises(ValueError):
            guard.vetoes(full, groups, {"a": "x"}, rows+[("b", 3, 2, 185, "-")])

    def test_other_groups_keep_both_possible_survivors(self):
        groups = dict(a="a", x="a", b="b", y="b", z="b")
        full = {tx: self.record(self.dna+b"AAA") for tx in groups}
        rows = [("x", 1, 0, 180, "+"), ("a", 2, 0, 180, "+"), ("z", 3, 0, 180, "+"),
                ("b", 4, 0, 183, "+"), ("y", 5, 0, 180, "+")]
        self.assertFalse(guard.vetoes(full, groups, {"a": "x"}, rows))
        swaps = {"a": "x", "b": "y"}
        self.assertEqual(set(guard.vetoes(full, groups, swaps, rows)), set(swaps))
        rows[-1] = ("y", 5, 0, 183, "+")
        rows.append(("b", 6, 0, 180, "+"))
        self.assertEqual(set(guard.vetoes(full, groups, swaps, rows)), {"a"})

    def test_length_both_directions_and_driver_definition(self):
        groups = dict(a="a", x="a", b="b")
        rows = [("x", 1, 0, 180, "+"), ("x", 2, 0, 177, "+"), ("b", 3, 0, 177, "+")]
        for a, x in ((200, 190), (190, 200), (189, 200), (200, 189)):
            full = {k: self.record(b"A"*n) for k, n in dict(a=a, x=x, b=200).items()}
            args = full, groups, {"a": "x"}, rows
            self.assertEqual(guard.filter_swaps(*args, "guard")["swaps"], {"a": "x"})
            kept = guard.filter_swaps(*args, "guard+length")["swaps"]
            self.assertEqual(bool(kept), min(a, x) == 190)
        with self.assertRaises(ValueError):
            guard.vetoes(full, groups, {"a": "x"}, rows+[("a", 1, 0, 180, "+")])

    def test_any_added_driver_but_no_unchanged_driver(self):
        groups = dict(a="a", x="a", b="b")
        full = {k: self.record(self.dna) for k in groups}
        full["x"] = self.record(b"G"*180+self.dna)
        rows = [("x", 1, 0, 180, "+"), ("x", 2, 180, 360, "+"), ("b", 3, 0, 180, "+")]
        self.assertIn("a", guard.vetoes(full, groups, {"a": "x"}, rows))
        rows.append(("a", 2, 0, 180, "+"))
        self.assertFalse(guard.vetoes(full, groups, {"a": "x"}, rows))

    def test_repeat_decisions_and_fasta_integrity(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            base, first, folder = dest/"base", dest/"first", dest/"filters"
            base.mkdir()
            first.mkdir()
            a, x = b">a\n"+b"C"*180+b"\n", b">x\n"+self.dna+b"\n"
            (base/"full.fa").write_bytes(a+x)
            (base/"rep.fa").write_bytes(a)
            (base/"map.tsv").write_text("transcript\trepresentative\tlength\na\ta\t180\nx\ta\t180\n")
            (first/"hybrid.fa").write_bytes(x)
            study.save(first/"hybrid.json", dict(swaps={"a": "x"}))
            (first/"occ.tsv").write_text("x\t1\t0\t180\t+\n")
            for name in study.TRIALS:
                (folder/name).mkdir(parents=True)
                for arm in guard.ARMS:
                    guard.trial(dest, folder/name/(arm+".fa"))
            self.assertEqual(len(guard.check_outputs(dest, folder)), 4)
            path = folder/"warm/guard.json"
            saved = path.read_bytes()
            path.write_bytes(saved+b" ")
            with self.assertRaises(ValueError):
                guard.check_outputs(dest, folder)
            path.write_bytes(saved)
            path.with_suffix(".fa").write_bytes(a+x)
            with self.assertRaises(ValueError):
                guard.check_outputs(dest, folder)

    def test_costs_charge_full_hybrid_and_each_filter_once(self):
        t = {k: dict(seconds=1, cpu_seconds=2, rss_bytes=3)
             for k in ("extract", "plan", "reduce", "reduced", "hybrid")}
        extra = {n: {m: dict(seconds=i, cpu_seconds=i+1) for i, m in enumerate(guard.ARMS, 1)}
                 for n in study.TRIALS}
        for m, expected in zip((*guard.BASES, *guard.ARMS), (0, 5, 6, 7), strict=True):
            costs = guard.costs(dict(first=t, warm=t), extra, m)
            self.assertEqual(costs["first_s"], expected)
            self.assertEqual(costs["warm_s"], expected)
            self.assertEqual(costs["warm_filter_s"], max(0, expected-5))


class Published(unittest.TestCase):
    def test_guard_panel_and_id_accounting(self):
        primary = study.PREVIOUS.with_name(study.STEM+".json")
        evidence = read(primary.with_name(guard.STEM+".json"))
        self.assertEqual(evidence["primary_sha256"], study.sha(primary))
        self.assertEqual(evidence["freeze_sha256"], study.digest(evidence["freeze"]))
        self.assertEqual(set(evidence["samples"]), set(study.RUNS))
        for run, sample in evidence["samples"].items():
            rows = sample["rows"]
            self.assertGreaterEqual(rows["hybrid"]["swaps"], rows["guard"]["swaps"])
            self.assertGreaterEqual(rows["guard"]["swaps"], rows["guard+length"]["swaps"])
            for arm in guard.ARMS:
                self.assertEqual(rows[arm]["records"], rows["rep"]["records"])
                for base in guard.BASES:
                    delta = sample["changes"][arm][base]
                    for field, key in (("cds", "recovered"), ("short_hits", "small"),
                                       ("duplicate_cds", "duplicate"), ("short_duplicate_cds", "short_duplicate")):
                        self.assertEqual(rows[arm][field]-rows[base][field],
                                         len(delta[key]["gained"])-len(delta[key]["lost"]))
                for name in study.TRIALS:
                    stage = evidence["freeze"]["samples"][run]["times"][name][arm]
                    self.assertAlmostEqual(rows[arm][name+"_s"], rows["hybrid"][name+"_s"]+stage["seconds"])
        for panel, totals in evidence["panels"].items():
            members = [s["rows"] for s in evidence["samples"].values() if s["panel"] == panel]
            for mode, row in totals.items():
                for k, v in row.items():
                    self.assertAlmostEqual(v, sum(r[mode][k] for r in members))

    def test_rows_and_locked_comparisons(self):
        table = study.PREVIOUS.with_name(study.STEM+".tsv")
        summary = read(table.with_suffix(".json"))
        self.assertEqual(summary["tsv_sha256"], study.sha(table))
        rows = study.swap.table(table)
        old = read(study.PREVIOUS)["samples"]
        for run in study.RUNS:
            sample = summary["samples"][run]
            by_mode = {r["catalog"]: r for r in rows if r["run"] == run}
            self.assertEqual(list(by_mode), [*study.CONTROLS, *policy.MODES])
            for mode in study.CONTROLS:
                for field in ("fasta_sha256", "sets_sha256", "cds", "duplicate_cds", "C", "D"):
                    self.assertEqual(by_mode[mode][field], str(old[run]["scores"][mode][field]))
            conf, all_swaps, hybrid = (int(by_mode[k]["swaps"]) for k in policy.MODES)
            counts = sample["selection"]
            self.assertEqual(all_swaps, conf+counts["uncertain"])
            self.assertEqual(hybrid, conf+counts["decisions"].get("verified", 0))
            self.assertEqual(counts["drivers"]+counts["competitors"], int(by_mode["hybrid"]["queries"]))
            self.assertLess(int(by_mode["hybrid"]["queries"]), int(by_mode["balanced"]["queries"]))
            for mode in study.MODES:
                row = by_mode[mode]
                self.assertEqual(row["records"], by_mode["rep"]["records"])
                delta = sample["changes_from_rep"][mode]
                for key, field in (("recovered", "cds"), ("small", "short_hits"), ("duplicate", "duplicate_cds")):
                    self.assertEqual(int(row[field])-int(by_mode["rep"][field]),
                                     len(delta[key]["gained"])-len(delta[key]["lost"]))


if __name__ == "__main__":
    unittest.main()
