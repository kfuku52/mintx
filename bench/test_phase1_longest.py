"""Offline checks for successive releases and the longest-per-group transforms."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase1_completeness as p
import phase1_longest as l
import phase1_panel as panel
import phase1_representatives as r


class Longest(unittest.TestCase):
    def select(self, tool, raw):
        with tempfile.TemporaryDirectory() as tmp:
            source, dest = Path(tmp)/"full.fa", Path(tmp)/"selected.fa"
            source.write_bytes(raw)
            stats = l.longest(tool, source, dest)
            return dest.read_bytes(), stats

    def test_rnaspades_nonadjacent_nodes_first_longest_and_winning_order(self):
        a = b">NODE_1_length_2_cov_3.0_g4_i0\nAC\n"
        b = b">NODE_2_length_3_cov_8_g1_i0 description\nTTT\n"
        c = b">NODE_3_length_4_cov_0.4_g4_i1\nGC\nAN\n"
        d = b">NODE_4_length_4_cov_9.9_g4_i2\nTTTT\n"
        out, stats = self.select("rnaspades", a+b+c+d)
        self.assertEqual(out, b+c)
        self.assertEqual(stats, dict(parent_records=4, parent_bases=13, records=2, bases=7,
                                     removed=2, tied_groups=1, numeric_singletons=0))

    def test_graph_integer_prefix_and_independent_numeric_ids(self):
        a = b">Graph_5_4_1 88.00\nAC\n"
        b = b">5\nT\n"
        c = b">Graph_50_0_1 8.0\nA\n"
        d = b">Graph_05_0_3.2 0.1\nGT\nA\n"
        e = b">Graph_5_2_2\nCCC\n"
        f = b">50\nGC\n"
        out, stats = self.select("translig", a+b+c+d+e+f)
        self.assertEqual(out, b+c+d+f)
        self.assertEqual((stats["numeric_singletons"], stats["tied_groups"]), (2, 1))

    def test_invalid_records_fail_closed(self):
        good = b">NODE_1_length_2_cov_1.0_g1_i0\nAC\n"
        for bad in (good.replace(b"_2_", b"_3_"), good.replace(b"_i0", b""),
                    good.replace(b"_g1", b"_gX"), good.replace(b"_i0", b"_i0_x"), good+good):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.select("rnaspades", bad)
        for bad in (b"", b"\n>1\nA\n", b">\nAC\n", b">1\n", b">1\nAC!\n", b">3\nA>4\nC\n",
                    b">Graph_1\nA\n", b">Graph_x_0_1\nA\n", b">Graph_2_\nA\n", b">1a\nT\n",
                    b">2\nAC\n>2 different\nA\n", b">Graph_1_0_1 9\nT\n>Graph_1_0_1 8\nA\n"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.select("translig", bad)
        with self.assertRaises(ValueError):
            self.select("rnabloom", b">1\nACT\n")

    def test_cutoff_requires_all_42_handoffs_and_excludes_seventh_species(self):
        batches = list(p.plan.jobs(p.FROZEN))
        jobs = dict.fromkeys(batches[:42], "1")
        jobs.update(l.JOBS)
        units = batches[:18]+[b+(".1" if i < 22 else ".3") for i, b in enumerate(batches[18:42], 18)]
        receipts = dict.fromkeys(units, "original")
        fixed = dict(jobs=jobs, receipts=receipts)
        with patch.object(l, "SNAPSHOT", p.campaign.digest(fixed)):
            self.assertEqual(l.cutoff(fixed), fixed)
            for state in (dict(fixed, jobs={**jobs, batches[41]: "2"}),
                          dict(fixed, jobs={**jobs, batches[42]: "3"}),
                          dict(fixed, receipts={**receipts, units[0]: "other"}),
                          dict(fixed, receipts={**receipts, units[-1]: "other"}),
                          dict(fixed, receipts={**receipts, batches[42]+".3": "later"}),
                          dict(fixed, receipts=dict.fromkeys(units[:-1], "original"))):
                with self.subTest(state=state), self.assertRaises(ValueError):
                    l.cutoff(state)

    def test_qc_eligible_ids_are_unique_sorted_and_bound_to_report(self):
        run = p.RICE
        with tempfile.TemporaryDirectory() as tmp, patch.object(p, "inputs", return_value=("qc", 2)):
            dest = Path(tmp)
            for raw in (b'["a","b"]', b'["a","a"]', b'["b","a"]', b'["a"]', b'["a","c"]'):
                report = dict(status="ok", expression=dict(eligible_sha256=p.digest(b'["a","b"]')))
                header = dict(extra_sha256=p.digest(raw))
                with patch.object(r, "supplement", return_value=(report, header, raw)):
                    info = dict(qc={run: "qc"})
                    if raw == b'["a","b"]':
                        r.eligible_targets({}, run, info, dest)
                        self.assertEqual((dest/"eligible.json").read_bytes(), raw)
                        with self.assertRaises(ValueError):
                            r.eligible_targets({}, run, dict(qc={run: "other"}), dest)
                    else:
                        with self.assertRaises(ValueError):
                            r.eligible_targets({}, run, info, dest)


class Release(unittest.TestCase):
    def setUp(self):
        def load(stem):
            path = p.EVIDENCE/(stem+".tsv")
            info = r.read(path.with_suffix(".json"))
            self.assertEqual(info["tsv_sha256"], p.sha(path))
            self.assertEqual(info["asof"], panel.ASOF)
            self.assertEqual(info["previous"]["asof"], "2026-12-25T20:34:17+09:00")
            self.assertEqual(info["previous"]["cutoff"], dict(
                limit=42, archived=42, jobs={"SRR10584696-rnabloom": "137199624",
                                            "SRR10584696-mintx-v3": "137202578"},
                snapshot_sha256="5e0315c8068966c768507c25457e6240660d6ad1ebf12cc28e6ac38f4d3960d4"))
            self.assertEqual(info["previous"]["cutoff"]["snapshot_sha256"], l.SNAPSHOT)
            self.assertEqual(tuple(info["matched_runs"]), panel.RUNS)
            with path.open() as f:
                reader = csv.DictReader(f, delimiter="\t")
                self.assertEqual(reader.fieldnames, p.FIELDS)
                return list(reader), info
        self.full, self.main = load("phase1_completeness")
        self.chosen, self.info = load("phase1_longest")

    def test_552d4e5e_tables_and_traces(self):
        prior = self.main["previous"]["previous"]
        self.assertEqual(prior["commit"], "552d4e5e")
        self.assertEqual(prior["asof"], "2026-12-25T20:00:01+09:00")
        self.assertEqual(prior["json_sha256"], l.PREVIOUS)
        self.assertEqual(prior["selected_json_sha256"], l.PREVIOUS_SELECTED)
        self.assertEqual(prior["cutoff"], dict(limit=41, archived=40, pending="SRR10584696-rnabloom",
                         job="137199624", snapshot_sha256="68f45e4ec3c6d44d9b0dea9fcb6b016f0a08463f1409b931cce0c1b4ad1b7e82"))
        self.assertEqual(p.digest(p.plan.encode(self.info["subsets"][:12])),
                         "285a43ab1b08b805a3f061dfc99fc8df0987890f996e86f2afacb44c014312e3")
        self.assertEqual(p.digest(p.plan.encode({k: self.info["inputs"][k] for k in l.RUNS})),
                         "4e9088dc28c042496d1820037da3da669e4e45bd683e8d9681ef88d9d59123a9")
        for rows, field, expected in (
                (self.full, "tsv_sha256", "30b34f040906c20486845d558470f3e8f03b32ce2c8051d75ef428ee9eecd809"),
                (self.chosen, "selected_tsv_sha256", "c57a596cf6b6e25a00e8182e421a2500128466dbbfc1c3433a29592e1c2d019c")):
            old = []
            for x in rows:
                if x["run"] not in l.RUNS:
                    continue
                if x["run"] == l.SIXTH and x["tool"] in ("mintx-v3", "rnabloom", p.REP):
                    x = {k: x[k] for k in ("run", "tool", "reference_comparison", "trial")}
                    if x["tool"] == "rnabloom":
                        x.update(status="pending", job="137199624")
                    else:
                        x.update(status="not_submitted")
                old.append(x)
            with tempfile.TemporaryDirectory() as tmp:
                self.assertEqual(l.write_tsv(Path(tmp)/"old.tsv", old)["tsv_sha256"], expected)
            self.assertEqual(prior[field], expected)

    def test_exact_previous_release_including_representatives(self):
        # Restore only the two formerly unscored cells and verify both historical digests.
        old, parents = [], []
        reps = {x["run"]: x for x in self.chosen if x["tool"] == p.REP}
        for x in self.full:
            if x["run"] not in r.RUNS:
                continue
            if x["run"] == "SRR31059543" and x["tool"] in ("translig", "rnabloom"):
                x = {k: v if k in ("run", "tool", "reference_comparison", "trial") else "" for k, v in x.items()}
                if x["tool"] == "translig":
                    x.update(status="pending", job="137163286")
                else:
                    x.update(status="not_submitted")
            parents.append(x)
            old.append(x)
            if x["tool"] == "mintx-v3":
                old.append(reps[x["run"]])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"old.tsv"
            self.assertEqual(l.write_tsv(path, parents)["tsv_sha256"], r.BASE)
            digest = l.write_tsv(path, old)["tsv_sha256"]
            self.assertEqual(digest, "c1e6c6235a5c283d1fd9c48fdd59cadaea357df70cb2e135a4f3084f692d0f90")
            self.assertEqual(digest, self.info["previous"]["previous"]["previous"]["tsv_sha256"])
            self.assertEqual(self.main["previous"], self.info["previous"])

    def test_trace_scores_and_omitted_measurements(self):
        self.assertEqual(self.info["parent_tsv_sha256"], self.main["tsv_sha256"])
        self.assertEqual(self.info["status_counts"], dict(ok=24))
        self.assertEqual(self.info["marker_calls"], 24*p.N)
        self.assertEqual(self.info["minimap2"], r.MM)
        self.assertEqual(self.info["minimap2_source_sha256"], l.MM_SOURCE)
        self.assertEqual(self.info["binary_sha256"], self.main["binary_sha256"])
        self.assertEqual(self.main["qc"][l.SIXTH], "3cc2f7c5c98bc22308a605b121bc4dba29df06c476c509cba422e7509ac6851a")
        reps = r.read(p.EVIDENCE/"phase1_representatives.json")
        self.assertEqual(self.info["previous"]["previous"]["previous"]["representative_binary_sha256"],
                         reps["previous"]["previous"]["binary_sha256"])
        self.assertEqual(self.info["binary_sha256"], reps["binary_sha256"])
        self.assertEqual(self.info["minimap2_sha256"], reps["minimap2_sha256"])
        parents = {(x["run"], x["tool"]): x for x in self.full}
        self.assertEqual(parents[l.SIXTH, "rnabloom"]["job"], "137199624")
        self.assertEqual(parents[l.SIXTH, "rnabloom"]["records"], "41286")
        self.assertEqual(parents[l.SIXTH, "mintx-v3"]["job"], "137202578")
        self.assertEqual(parents[l.SIXTH, "rnabloom"]["receipt_sha256"],
                         "a21822ec362c525920ab67b17154e66a3eb822871b4073bee1a90bff32c981cd")
        self.assertEqual(parents[l.SIXTH, "mintx-v3"]["receipt_sha256"],
                         "80b4a2c27959d832a9509bdba9a751b297b3bd53ebd79622cf94e6e9dfd1b96d")
        new = {x["unit"]: x for x in self.main["previous"]["new_full"]}
        self.assertEqual(set(new), {"SRR10584696-mintx-v3.3", "SRR10584696-rnabloom.3"})
        new.update({x["unit"]: x for x in self.main["previous"]["previous"]["new_full"]})
        self.assertEqual(set(new), {"SRR31059543-translig.3", "SRR31059543-rnabloom.3",
                                    "SRR10584696-translig.3", "SRR10584696-rnaspades.3",
                                    "SRR10584696-mintx-v3.3", "SRR10584696-rnabloom.3"})
        additional = {x["unit"]: x for x in self.main["new_full"]}
        self.assertEqual(set(additional), {p.selected(run, t) for run in panel.RUNS[6:] for t in p.TOOLS})
        new.update(additional)
        subsets = {(x["run"], x["tool"]): x for x in self.info["subsets"]}
        self.assertEqual(set(subsets), {(run, t) for run in panel.RUNS for t in ("translig-longest", "rnaspades-longest")})
        self.assertEqual([(x["run"], x["tool"]) for x in self.chosen],
                         [(run, t) for run in panel.RUNS for t in l.DERIVED.values()])
        for x in self.full+self.chosen:
            run, tool = x["run"], x["tool"]
            self.assertEqual(x["trial"], "1" if run == p.RICE else "3")
            self.assertEqual(x["status"], "ok")
            self.assertEqual(x["genetic_code"], "6" if run == p.CILIATE else "1")
            self.assertEqual(x["estimator"], p.ESTIMATOR)
            self.assertEqual(x["lineage_sha256"], p.LINEAGE_SHA)
            self.assertEqual(int(x["n"]), p.N)
            self.assertEqual(int(x["C"]), int(x["S"])+int(x["D"]))
            self.assertEqual(sum(int(x[k]) for k in "CFM"), p.N)
            for k in "CSDFM":
                self.assertAlmostEqual(float(x[k+"_pct"]), 100*int(x[k])/p.N)
            for k in ("assembly_sha256", "summary_sha256", "marker_sha256"):
                self.assertRegex(x[k], "^[a-f0-9]{64}$")
            inputs = self.info["inputs"][run]
            self.assertEqual(inputs["qc"], self.main["qc"][run])
            self.assertEqual(inputs["targets"], int(x["targets"]))
            self.assertEqual(inputs["accession"], p.PANEL[run]["accession"])
            self.assertEqual(set(inputs["references"]), {"rna.fna.gz", "genomic.fna.gz"})
            for h in [inputs["eligible_sha256"], inputs["report_sha256"], *inputs["references"].values()]:
                self.assertRegex(h, "^[0-9a-f]{64}$")
            n = int(x["records"])
            self.assertAlmostEqual(float(x["f1"]), 200*int(x["matches"])/(n+int(x["targets"])), places=7)
            self.assertAlmostEqual(float(x["chimera_pct"]), 100*int(x["chimera_candidates"])/n, places=5)
            self.assertTrue(0 <= int(x["partial"]) <= n-int(x["matches"]))
            if (run, tool) in subsets:
                trace = subsets[run, tool]
                parent = parents[run, trace["parent_tool"]]
                self.assertEqual(l.DERIVED[trace["parent_tool"]], tool)
                self.assertEqual(trace["parent_assembly_sha256"], parent["assembly_sha256"])
                self.assertEqual(trace["parent_records"], int(parent["records"]))
                self.assertEqual(trace["removed"], int(parent["records"])-n)
                self.assertTrue(0 < trace["bases"] < trace["parent_bases"])
                self.assertEqual(trace["numeric_singletons"] > 0, tool == "translig-longest")
                for k in ("trial", "records", "genetic_code", "assembly_sha256", "summary_sha256", "marker_sha256"):
                    self.assertEqual(str(trace[k]), x[k])
                for k in ("rna_paf_sha256", "genome_paf_sha256"):
                    self.assertRegex(trace[k], "^[a-f0-9]{64}$")
                self.assertTrue(all(x[k] == "" for k in (*l.RESOURCES, "proper_pct", "properly_paired")))
            elif tool in p.TOOLS and p.selected(run, tool) in new:
                trace = new[p.selected(run, tool)]
                for k in ("zip_sha256", "report_sha256", "receipt_sha256"):
                    self.assertRegex(x[k], "^[0-9a-f]{64}$")
            else:
                continue
            self.assertAlmostEqual(float(x["f1_95"]), 200*trace["matches_95"]/(n+int(x["targets"])), places=7)

    def test_common_denominators_and_pairing(self):
        runs, totals, reduced = l.compare(self.full, self.chosen)
        self.assertEqual(tuple(runs), panel.RUNS)
        for tool, name in l.DERIVED.items():
            rows = [x for x in self.chosen if x["run"] in runs and x["tool"] == name]
            for k in p.TOTALS:
                self.assertEqual(reduced[name][k], sum(int(x[k]) for x in rows))
            for k in l.MEANS:
                self.assertAlmostEqual(reduced[name][k], sum(float(x[k]) for x in rows)/8)
            self.assertLess(reduced[name]["records"], totals[tool]["records"])
            self.assertFalse(set(l.RESOURCES).intersection(reduced[name]))
        for bad in (self.chosen[1:], self.chosen+self.chosen[:1]):
            with self.assertRaises(ValueError):
                l.compare(self.full, bad)
        for changes in (dict(targets="1"), dict(trial="3"), dict(seconds="0"), dict(proper_pct="0"),
                        dict(job="1"), dict(records="9999999"), dict(status="failed")):
            bad = self.chosen.copy()
            bad[1] = dict(bad[1], **changes)
            with self.assertRaises(ValueError):
                l.compare(self.full, bad)
        with self.assertRaisesRegex(ValueError, "missing remap"):
            l.compare(self.full, [dict(self.chosen[0], properly_paired=""), *self.chosen[1:]])
        with self.assertRaisesRegex(ValueError, "incomplete release"):
            l.tables(self.full[:-4], self.chosen[:-3], expected=panel.RUNS)


if __name__ == "__main__":
    unittest.main()
