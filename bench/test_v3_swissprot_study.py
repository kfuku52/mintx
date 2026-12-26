"""Offline checks for the extractor, blind selection, scoring audit and public evidence."""
import csv
from pathlib import Path
import subprocess
import tempfile
import unittest

import v3_swissprot_study as study
import v3_swissprot_study_report as report
from v3_swissprot_study import panel, prior, selector


class Extractor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        cls.binary = cls.root/"orfs"
        subprocess.run(["rustc", "--edition=2021", study.BENCH/(study.STEM+".rs"),
                        "-o", cls.binary], check=True)

    def query(self, dropped, reps):
        full, rep, query, occ, counts = [self.root/k for k in ("full", "rep", "query", "occ", "counts")]
        rep.write_text("".join(f">r{i}\n{dna}\n" for i, dna in enumerate(reps)))
        full.write_text(rep.read_text()+"".join(f">d{i}\n{dna}\n" for i, dna in enumerate(dropped)))
        subprocess.run([self.binary, full, rep, query, occ, counts], check=True)
        lines = query.read_text().splitlines()
        peptides = dict(zip((s[1:] for s in lines[::2]), lines[1::2], strict=True))
        with occ.open() as stream:
            found = [(peptides[q], tx, int(a), int(b), strand)
                     for q,tx,a,b,strand in csv.reader(stream, delimiter="\t")]
        return found, list(map(int, counts.read_text().split()))

    def test_internal_short_reverse_and_synonymous_deduplication(self):
        a = "GTG"+"GCT"*29+"TGA"
        b = "TTG"+"AAA"*34+"TAG"
        unit = "TAA"+a+b+"ATG"+"GCC"*29+"TAA"
        rc = prior.reverse(unit.encode()).decode()
        found, (total, distinct, represented) = self.query([unit, rc], ["CCC"*80])
        self.assertIn(("M"+"A"*29, "d0", 3, 93, "+"), found)
        self.assertIn(("M"+"K"*34, "d0", 96, 201, "+"), found)
        self.assertIn(("M"+"K"*34, "d1", len(rc)-201, len(rc)-96, "-"), found)
        self.assertEqual(sum(pep == "M"+"A"*29 for pep, *_ in found), 4)
        self.assertEqual(distinct-represented, len({row[0] for row in found}))
        self.assertGreaterEqual(total-distinct, 4)

    def test_partial_rep_one_continuous_witness_and_ambiguity(self):
        core = "GCT"*10+"GAA"*10+"TTC"*10
        unit = "ATG"+core+"TAA"
        q = "M"+"A"*10+"E"*10+"F"*10
        def present(reps):
            return q in {v[0] for v in self.query([unit], reps)[0]}
        self.assertTrue(present([core[:60], core[30:]]))
        self.assertTrue(present([core[:78]]))
        self.assertFalse(present([core[:81]]))
        self.assertFalse(present([prior.reverse(core.encode()).decode()]))
        bad = ["ATG"+core[:42]+"NNN"+core[45:]+"TAA", "ATG"+core, "ATG"+core[:84]+"TAA"]
        self.assertFalse(any(row[0].startswith("M"+"A"*10) for row in self.query(bad, ["CCC"*80])[0]))


class Selection(unittest.TestCase):
    def test_genus_mask_removes_public_label_markup(self):
        self.assertEqual([study.genus(run) for run in study.RUNS],
                         ["Escherichia", "Bacillus", "Synechocystis", "Streptomyces"])

    def test_hsp_boundaries_same_subject_distinct_peptides_and_exclusion(self):
        def hit(q, label, pid=40, qc=80, sc=90):
            return q, "sp|X|A", pid, qc, sc, "1e-5", 70, f"Protein OS={label} OX=1"
        rows = [hit("q1", "Alpha a"), hit("q2", "Alpha b"), hit("q1", "Beta c"),
                hit("q3", "Beta c", qc=79.9), hit("q3", "Beta c", sc=89.9),
                hit("q3", "Beta c", pid=39)]
        owners = {"q1": ["a", "c"], "q2": ["b"], "q3": ["b"]}
        ranks, labels = selector.support(rows, owners)
        self.assertEqual(labels, {"q1": {"Alpha a", "Beta c"}, "q2": {"Alpha b"}})
        self.assertEqual(selector.choose(ranks, owners, dict(a=30,b=25,c=20), (2,45)), {"c":"q1","b":"q2"})
        self.assertEqual(set(selector.support(rows, owners, "Alpha")[0]), {"q1"})
        with self.assertRaises(ValueError):
            selector.support([hit("q4", "Alpha b")], owners)
        with self.assertRaises(ValueError):
            selector.support([hit("q1", "Alpha b", pid="nan")], owners)

    def test_multi_orf_paid_once_budget_and_ties(self):
        owners = {"q1": ["b","a"], "q2": ["b","c"], "q3": ["c"]}
        sizes = dict(a=90,b=90,c=60)
        ranks = dict(q3=40,q2=60,q1=60)
        for limits in [(1,150),(2,149)]:
            self.assertEqual(selector.choose(ranks, owners, sizes, limits), {"b":"q1"})
        self.assertEqual(selector.choose(ranks, owners, sizes, (2,150)), {"b":"q1","c":"q3"})

    def test_saved_hits_bound_to_query_database_engine_parameters_and_payload(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            tools = {"diamond":"v","swiss.dmnd":"db"}
            for k in ("hits.tsv", "query.faa"):
                (root/k).write_text(k)
            cache = root/"cache.json"
            key = selector.cache_key(root, tools)
            panel.save(cache, key)
            self.assertEqual(selector.check_cache(root, tools), key)
            with self.assertRaises(ValueError):
                selector.check_cache(root, tools, selector.INDEXED)
            for name in key:
                with self.subTest(name=name), self.assertRaises(ValueError):
                    panel.save(cache, {**key, name:"changed"})
                    selector.check_cache(root, tools)

    def test_whole_ordered_representatives_and_no_search_path(self):
        with tempfile.TemporaryDirectory() as temp:
            d = Path(temp)
            rep = "".join(f">r{i}\n{'A'*120}\n" for i in range(50))
            (d/"rep.fa").write_text(rep)
            (d/"full.fa").write_text(">a\n"+"C"*99+"\n"+rep)
            (d/"occ.tsv").write_text("q0\ta\t0\t96\t+\n")
            selector.select(d, d, "orf")
            full, reps, added = (prior.r.fasta(d/(k+".fa")) for k in ("full","rep","orf"))
            stats = study.read(d/"orf.json")
            self.assertEqual(added, full)
            study.validate_subset(full, reps, added, stats)
            for bad in [dict(reversed(added.items())), {**added, "r1":(1,b"C")}, reps]:
                with self.assertRaises(ValueError):
                    study.validate_subset(full, reps, bad, stats)
            (d/"occ.tsv").write_text("q0\tr5\t0\t96\t+\n")
            with self.assertRaises(ValueError):
                selector.select(d, d, "orf")

    def test_trigger_projection_checks_indels_and_both_strands(self):
        for strand in "+-":
            h = prior.worker.pro.Hit("chr", 100, 120, 500, strand, 30, 51,
                                     ((5,"="),(2,"I"),(10,"X"),(1,"D"),(4,"=")))
            f = ("chr", 103, 117, "+")
            self.assertEqual(report.projected(h, (30,51,strand), f), 13)
            self.assertEqual(report.projected(h, (30,51,"-" if strand=="+" else "+"), f), 0)
            # The last six query bases span 114 and 116 around the deletion,
            # plus 113. The first six include an insertion after 104.
            self.assertEqual(report.projected(h, (30,36,strand), f), 2 if strand=="+" else 3)
            self.assertEqual(report.projected(h, (30,35,strand), f), 2)


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = prior.p.EVIDENCE/(study.STEM+".tsv")
        cls.meta = study.read(cls.table.with_suffix(".json"))
        with cls.table.open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            cls.fields = reader.fieldnames
            cls.rows = list(reader)

    def test_pins_and_order(self):
        m = self.meta
        prior.frozen()
        self.assertEqual(m["base"], panel.BASE)
        self.assertEqual((m["source_sha256"],m["export_sha256"]), (panel.SOURCE,panel.EXPORT))
        self.assertEqual((m["pairs"],m["seed"]), (5000000,20261221))
        self.assertEqual(m["lineage"], prior.p.BACTERIAL_DB._asdict())
        self.assertEqual(m["tools"]["bacterial_index_sha256"], prior.panel.INDEX_SHA)
        self.assertEqual(m["mm_sha256"], prior.panel.l.MM_SOURCE)
        self.assertEqual((m["swiss_sha256"],m["diamond"]), (panel.SWISS,panel.DM))
        self.assertEqual(m["search_options"], selector.SEARCH)
        self.assertEqual(m["indexed_options"], selector.INDEXED)
        self.assertEqual(m["assembly_options"], prior.OPTIONS)
        self.assertEqual(m["tsv_sha256"], study.sha(self.table))
        self.assertEqual(self.fields, report.FIELDS)
        self.assertEqual([(x["run"],x["catalog"]) for x in self.rows],
                         [(r,c) for r in study.RUNS for c in study.CATALOGS])
        for name,digest in m["pins"].items():
            if name != "Cargo.lock":
                self.assertEqual(study.sha(prior.plan.ROOT/name), digest, name)
        for name,digest in m["scripts"].items():
            self.assertEqual(study.sha(study.BENCH/name), digest, name)

    def test_repeatability_scoring_limits_and_turnover(self):
        old = study.read(prior.p.EVIDENCE/"v3_prokaryote_study.json")["inputs"]
        for run,sample in self.meta["samples"].items():
            for k,v in sample["inputs"].items():
                self.assertEqual(v, old[run][k])
            first, warm = (sample["assembly"][k] for k in ("first","warm"))
            for key in ("input_sha256","non_time_sha256","binary_sha256"):
                self.assertEqual(first[key], warm[key])
            for key in prior.OUTPUTS:
                if key != "report.tsv":
                    self.assertEqual(first["outputs"][key], warm["outputs"][key])
                    self.assertEqual(first["outputs"][key], old[run]["builds"]["base"]["outputs"][key])
            self.assertEqual(first["binary_sha256"], self.meta["tools"]["scorer_sha256"])
            self.assertEqual(first["input_sha256"], old[run]["input_sha256"])
            scores, changes = sample["scores"], sample["changes_from_rep"]
            rep = scores["rep"]
            search = sample["search"]
            self.assertLessEqual(search["same_species"], search["same_genus"])
            self.assertLessEqual(search["only_same_species"], search["only_same_genus"])
            self.assertEqual(search["queries"] + search["represented"], search["distinct"])
            self.assertEqual(search["supported"], sample["selection"]["swiss"]["eligible"])
            self.assertEqual(search["supported"]-search["only_same_genus"],
                             sample["selection"]["cross"]["eligible"])
            for row in (r for r in self.rows if r["run"] == run):
                kind = row["catalog"]
                m, delta = scores[kind], changes[kind]
                for key in set(m).intersection(self.fields):
                    self.assertEqual(row[key], str(m[key]))
                for group, k, prefix in (("recovered","cds",""),("small","short_hits","short_")):
                    self.assertFalse(delta[group]["lost"])
                    gain = delta[group]["gained"]
                    self.assertEqual(len(gain), len(set(gain)))
                    self.assertEqual(len(gain), int(row[prefix+"gained"]))
                    self.assertEqual(m[k]-rep[k], len(gain))
                    self.assertLessEqual(set(gain), set(changes["full"][group]["gained"]))
                self.assertLessEqual(set(delta["small"]["gained"]), set(delta["recovered"]["gained"]))
                self.assertEqual(m["n"],116)
                for field,complete in (("C","SD"),("D","D")):
                    diff = sum((b in complete)-(a in complete) for a,b in delta["marker_changes"].values())
                    self.assertEqual(m[field]-rep[field],diff)
                if kind in study.MODES:
                    self.assertLessEqual(set(delta["trigger_overlap"]), set(delta["recovered"]["gained"]))
                    self.assertEqual(search["files"][kind+".fa"], m["fasta_sha256"])
                    for i,k in enumerate(("records","bases")):
                        added = m[k]-rep[k]
                        self.assertEqual(added,int(row["added_"+k]))
                        self.assertTrue(0 <= added <= sample["selection"][kind]["limits"][i] <= rep[k]//50)
                        if kind == "matched":
                            self.assertLessEqual(m[k], scores["swiss"][k])
                else:
                    self.assertEqual(first["outputs"][kind+".fa"], m["fasta_sha256"])
                if kind in ("swiss","orf","full"):
                    self.assertTrue(all(float(row[k]) > 0 for k in ("first_s","warm_s","cpu_s","rss_bytes")))
                if kind == "swiss":
                    self.assertEqual(rep["chimera_sha256"], m["chimera_sha256"])
                    for ext in ("fa", "json"):
                        self.assertEqual(search["files"]["swiss."+ext],
                                         search["files"]["indexed/indexed."+ext])
                    for phase in ("first", "warm"):
                        t = sample["timing"][phase]
                        self.assertAlmostEqual(float(row["indexed_"+phase+"_s"]),
                                               sum(v["seconds"] for k,v in t.items()
                                                   if k.startswith("indexed_")))
                    self.assertAlmostEqual(float(row["warm_s"]),sum(float(row[k+"_s"]) for k in
                                           ("extract","search","save_cache","post")))
                    self.assertAlmostEqual(float(row["cached_s"]),sum(sample["timing"]["warm"][k]["seconds"]
                                           for k in ("cached_extract","cached_post")))

    def test_paired_measurement_matches_every_deterministic_output(self):
        manifest = study.read(self.table.with_name(study.STEM+"_pair.json"))
        self.assertEqual(manifest["script_sha256"], study.sha(study.BENCH/(study.STEM+"_pair.py")))
        self.assertEqual(manifest["study_sha256"], study.sha(self.table.with_suffix(".json")))
        self.assertEqual(tuple(manifest["samples"]), study.RUNS)
        for run, pair in manifest["samples"].items():
            sample = self.meta["samples"][run]
            for k in prior.OUTPUTS:
                if k != "report.tsv":
                    self.assertEqual(pair["outputs"][k], sample["assembly"]["warm"]["outputs"][k])
            for name in (*study.SEARCH_FILES, "indexed.fa", "indexed.json"):
                self.assertEqual(pair["indexed"][name], sample["search"]["files"]["indexed/"+name])
            self.assertAlmostEqual(pair["wall_s"], sum(t["seconds"] for t in pair["times"].values()))
            self.assertTrue(pair["assembly"]["seconds"] > 0 and pair["wall_s"] > 0)


if __name__ == "__main__":
    unittest.main()
