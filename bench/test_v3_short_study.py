"""Offline fixtures and consistency checks for the paired terminal-tag study."""
import csv
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

if __package__:
    from . import v3_short_study as study
else:
    import v3_short_study as study


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Study(unittest.TestCase):
    def setUp(self):
        self.tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.root = Path(self.tmp)

    def test_global_assignment_before_strata(self):
        # An independent low-only matching could count "a" as well as "z".
        graph = {"q": {"a", "z"}, "r": {"c", "d"}, "s": {"c"}}
        self.assertEqual(study.assigned_targets(graph), {"z", "c", "d"})
        self.assertEqual(study.assigned_targets(dict(reversed(graph.items()))), {"z", "c", "d"})
        self.assertEqual(study.assigned_targets({}), set())
        results = (({}, {"z"}, {"a", "z"}), ({}, {"a"}, {"a"}))
        rows = list(study.changes("run", "full", {"low": {"a"}, "all": {"a", "z"}}, results))
        self.assertEqual((rows[0]["gained"], rows[0]["edge_gains"]), (1, 0))
        self.assertEqual((rows[1]["gained"], rows[1]["lost"]), (1, 1))

    def test_independent_cohorts_share_queries_but_not_within_a_matching(self):
        graph = {"q": {"a", "b", "z"}, "r": {"c", "d"}, "s": {"c"}}
        groups = dict(all=set("abcdz"), short=set("abc"), low=set("abd"), both=set("ab"))
        rows = study.separate_matches(graph, groups, study.assigned_targets(graph))
        self.assertEqual(list(rows), [
            dict(group="short", eligible=3, separate=2, assigned=1, minimum=1),
            dict(group="low", eligible=3, separate=2, assigned=1, minimum=1),
            dict(group="both", eligible=2, separate=1, assigned=0, minimum=0)])

    def test_fixed_filters_and_partial_denominator(self):
        fa = self.root / "full.fa"
        fa.write_text("".join(f">{q}\n{'C'*length}\n" for q, length in
                              [("q", 500), ("r", 100), ("s", 100), ("u", 100), ("v", 100)]))
        paf = self.root / "full.paf"
        paf.write_text("q\t500\t0\t450\t-\tt\t499\t0\t450\t428\t450\t0\ttp:A:S\n"
                       "r\t100\t0\t100\t+\tx\t200\t0\t100\t95\t100\t60\n"
                       "s\t100\t0\t100\t+\ty\t100\t0\t100\t94\t100\t60\n"
                       "v\t100\t0\t99\t+\ty\t100\t0\t99\t99\t99\t60\n")
        genes = {"t": "a", "x": "b", "y": "c"}
        groups = dict(all=set(genes), short={"t"}, low={"x"}, both=set())
        stats, matched, edges = study.score(fa, paf, genes, groups, separate=True)
        self.assertEqual((matched, edges), ({"t"}, {"t"}))
        self.assertEqual([r["separate"] for r in stats["cohorts"]], [1, 0, 0])
        self.assertEqual((stats["lt500"], stats["partial"], stats["bi95"]), (4, 1, 0))
        self.assertEqual((stats["precision_pct"], stats["f1_pct"]), (20, 25))

    def test_rescue_lengths_reasons_duplicates_and_id_collisions(self):
        full = self.root / "full.fa"
        full.write_text(f">rescue_1\n{'C'*300}\n")
        records = [("depth_1", "A"*299), ("depth_2", "A"*300), ("depth_3", "T"*300),
                   ("depth_4", "G"*300), ("depth_5", "C"*499), ("depth_6", "C"*500),
                   ("length_1", "C"*310), ("depth_7", "C"*499)]
        (self.root / "filtered.fa").write_text("".join(
            f">filtered_{name}\n{seq}\n" for name, seq in records))
        study.rescue(self.root)
        output = self.root / "rescue.fa"
        self.assertTrue(output.read_bytes().startswith(full.read_bytes()))
        self.assertEqual(study.transcript_output.lengths_of(output),
                         {"rescue_1": 300, "rescue_2": 300, "rescue_3": 499})

    def test_replay_checks_both_digests(self):
        fa, paf = self.root / "full.fa", self.root / "full.paf"
        fa.write_bytes(b"query")
        paf.write_bytes(b"hit")
        expected = dict(fasta_sha256=study.sha(fa), paf_sha256=study.sha(paf))
        study.check_catalog(fa, paf, expected)
        for key in expected:
            with self.subTest(key=key), self.assertRaises(ValueError):
                study.check_catalog(fa, paf, {**expected, key: "changed"})

    def test_pinned_inputs_and_reference_thresholds(self):
        run = "plant"
        d = self.root / "graph-ablation-20261225/inputs" / run
        q = self.root / "shirokane-v3-busco-20261220/input" / run / "quant.sf"
        d.mkdir(parents=True)
        q.parent.mkdir(parents=True)
        q.write_text("Name\tTPM\na\t1\nb\t4.999\nc\t5\nd\t0.999\n")
        targets = [("a", 499), ("b", 500), ("c", 400), ("d", 199)]
        (d / "templates.fa").write_text("".join(f">{k}\n{'C'*n}\n" for k, n in targets))
        for mate in ("r1", "r2"):
            (d / (mate + ".fq")).write_text(mate)
        row = dict(run=run, eligible="3", salmon=study.sha(q), reference=study.sha(d / "templates.fa"),
                   r1=study.sha(d / "r1.fq"), r2=study.sha(d / "r2.fq"),
                   eligible_sha256=hashlib.sha256(json.dumps(["a", "b", "c"]).encode()).hexdigest())
        _, _, groups = study.verify(self.root, row)
        self.assertEqual(groups, dict(all={"a", "b", "c"}, short={"a", "c"}, low={"a", "b"}, both={"a"}))
        for key in ("r1", "r2", "reference", "salmon", "eligible_sha256", "eligible"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                study.verify(self.root, {**row, key: "0"})

    def test_repeat_check_includes_graph_and_filters(self):
        for name in study.OUTPUTS:
            (self.root / name).write_bytes(b"data")
        report = self.root / "report.tsv"
        report.write_text("k\t25\ntotal_ms\t30\n")
        initial = study.fingerprint(self.root)
        report.write_text("k\t25\ntotal_ms\t40\n")
        self.assertEqual(study.fingerprint(self.root), initial)
        for name in study.OUTPUTS:
            path = self.root / name
            path.write_bytes(b"changed")
            self.assertNotEqual(study.fingerprint(self.root), initial)
            path.write_bytes(b"data")
        report.write_text("k\t23\ntotal_ms\t30\n")
        self.assertNotEqual(study.fingerprint(self.root), initial)

    def test_missed_segment_usage_and_overhang(self):
        def alignment(query, target, length=100, ref=100):
            return f"{query}\t{length}\t0\t100\t+\t{target}\t{ref}\t0\t100\t100\t100\t60\n"

        (self.root / "graph.gfa").write_text("P\tq\tu1-,u2+\t25M\n")
        (self.root / "full.paf").write_text(alignment("q", "a") + alignment("r", "b", length=120)
                                             + alignment("s", "c", ref=125))
        (self.root / "filtered.paf").write_text(alignment("filtered_depth_4", "b"))
        (self.root / "segments.paf").write_text(alignment("u1", "b") + alignment("u3", "c")
                                                 + alignment("u4", "a"))
        rows = list(study.diagnose(self.root, {"all": set("abc")}))
        self.assertEqual(rows, [dict(group="all", edges=1, near=1, overhang=1,
                                     segments=2, unused=1, filtered_depth=1, filtered=1)])


class Evidence(unittest.TestCase):
    def test_separate_and_rescued_panel(self):
        directory = study.MANIFEST.parent
        original = {(r["run"], r["catalog"], r["group"]): r
                    for r in table(directory / "v3_short_study_strata.tsv") if r["group"] != "all"}
        rows = table(directory / "v3_short_study_separate.tsv")
        cells = {(r["run"], r["catalog"], r["group"], r["arm"]): r for r in rows}
        self.assertEqual(len(rows), len(cells))
        self.assertEqual(set(cells), {(*key, arm) for key in original for arm in study.ARMS}
                         | {(*key, "rescue") for key in original if key[1] == "full"})
        for (run, catalog, group, arm), row in cells.items():
            base = original[run, catalog, group]
            self.assertEqual(row["eligible"], base["eligible"])
            self.assertTrue(0 <= int(row["minimum"]) <= int(row["assigned"])
                            <= int(row["separate"]) <= int(row["eligible"]))
            if arm == "rescue":
                prior = cells[run, catalog, group, "candidate"]
                self.assertGreaterEqual(int(row["separate"]), int(prior["separate"]))
            else:
                self.assertEqual(row["assigned"], base["control" if arm == "disabled" else "candidate"])
                self.assertLessEqual(int(row["separate"]),
                                     int(base["edges" if arm == "disabled" else "new_edges"]))

        primary = {r["run"]: r for r in table(directory / "v3_short_study.tsv")
                   if r["catalog"] == "full" and r["arm"] == "candidate"}
        extra = table(directory / "v3_short_study_rescue.tsv")
        self.assertCountEqual([r["run"] for r in extra], primary.keys())
        for row in extra:
            base = primary[row["run"]]
            added = int(row["added"])
            short = [cells[row["run"], "full", "short", arm] for arm in ("candidate", "rescue")]
            new_ids = set(filter(None, row["new_short_ids"].split(",")))
            for key in ("minimum", "assigned", "separate"):
                self.assertEqual(int(short[1][key]) - int(short[0][key]), len(new_ids))
            n, q, t = (int(row[k]) for k in ("bi90", "records", "eligible"))
            self.assertEqual(row["eligible"], base["eligible"])
            self.assertEqual(row["lt300"], base["lt300"])
            for key in ("records", "lt500"):
                self.assertEqual(int(row[key]) - int(base[key]), added)
            for key in ("bi90", "bi95", "partial", "split", "split5"):
                self.assertTrue(0 <= int(row[key]) - int(base[key]) <= added)
            for key, want in (("precision_pct", 100*n/q), ("recall_pct", 100*n/t),
                              ("f1_pct", 200*n/(q+t))):
                self.assertAlmostEqual(float(row[key]), want, places=6)
            for key in ("wall_s", "cpu_s", "rss_bytes"):
                self.assertGreater(float(row[key]), 0)

    def test_complete_paired_panel(self):
        directory = study.MANIFEST.parent
        runs = {row["run"]: int(row["eligible"]) for row in table(study.MANIFEST)}
        cells = {(run, catalog) for run in runs for catalog in ("full", "rep")}
        results = table(directory / "v3_short_study.tsv")
        stats = {(r["run"], r["catalog"], r["arm"]): r for r in results}
        self.assertEqual(len(results), len(stats))
        self.assertEqual(set(stats), {(*key, arm) for key in cells for arm in study.ARMS})
        for row in results:
            n, q, t = (int(row[k]) for k in ("bi90", "records", "eligible"))
            self.assertEqual(t, runs[row["run"]])
            self.assertLessEqual(int(row["bi95"]), n)
            self.assertLessEqual(int(row["lt300"]), int(row["lt500"]))
            self.assertLessEqual(int(row["split5"]), int(row["split"]))
            for key, want in (("precision_pct", 100*n/q), ("recall_pct", 100*n/t),
                              ("f1_pct", 200*n/(q+t))):
                self.assertAlmostEqual(float(row[key]), want, places=6)
        groups = ("all", "short", "low", "both")
        strata = table(directory / "v3_short_study_strata.tsv")
        self.assertEqual(len(strata), len(groups) * len(cells))
        self.assertEqual({(r["run"], r["catalog"], r["group"]) for r in strata},
                         {(*key, group) for key in cells for group in groups})
        for row in strata:
            n = {k: int(v) for k, v in row.items() if k not in ("run", "catalog", "group")}
            self.assertEqual(n["candidate"] - n["control"], n["gained"] - n["lost"])
            self.assertEqual(n["new_edges"] - n["edges"], n["edge_gains"] - n["edge_losses"])
            for arm, key, edge in zip(study.ARMS, ("control", "candidate"), ("edges", "new_edges")):
                self.assertLessEqual(n[key], n[edge])
                self.assertLessEqual(n[edge], n["eligible"])
                if row["group"] == "all":
                    cell = stats[row["run"], row["catalog"], arm]
                    self.assertEqual(n[key], int(cell["bi90"]))
                    self.assertEqual(n["eligible"], int(cell["eligible"]))
        diag = table(directory / "v3_short_study_diagnosis.tsv")
        self.assertEqual({(r["run"], r["group"], r["edges"]) for r in diag},
                         {(r["run"], r["group"], r["edges"]) for r in strata if r["catalog"] == "full"})
        times = table(directory / "v3_short_study_timings.tsv")
        for run in runs:
            for arm in study.ARMS:
                repeats = [r for r in times if r["run"] == run and r["arm"] == arm]
                self.assertEqual([r["trial"] for r in repeats], ["0", "1", "2"])
                self.assertEqual(len({r["output_sha256"] for r in repeats}), 1)
                for r in repeats:
                    self.assertGreater(float(r["wall_s"]), 0)
                    self.assertGreater(int(r["rss_bytes"]), 0)


if __name__ == "__main__":
    unittest.main()
