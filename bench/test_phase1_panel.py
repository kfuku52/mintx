"""Offline contracts for the frozen 12-species comparison."""
import csv
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import phase1_panel as panel
from phase1_panel import campaign, l, p, plan, r


def load_table(stem):
    path = p.EVIDENCE/("phase1_"+stem+".tsv")
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Methods(unittest.TestCase):
    def test_fixed_prefix(self):
        batches = list(plan.jobs(p.FROZEN))[:66]
        units = batches[:18] + [b+(".1" if i < 22 else ".3") for i, b in enumerate(batches[18:], 18)]
        jobs = {b: str(i) for i, b in enumerate(batches)}
        jobs.update(l.JOBS)
        jobs[panel.LAST] = "137281507"
        state = dict(jobs=jobs, receipts=dict.fromkeys(units, "receipt"))
        first = {k: dict(list(v.items())[:42]) for k, v in state.items()}
        with patch.object(panel, "SNAPSHOT", campaign.digest(state)), patch.object(l, "SNAPSHOT", campaign.digest(first)):
            self.assertEqual(panel.cutoff(state), state)
            for changes in [dict(jobs={**jobs, panel.LAST: "123"}), dict(jobs={**jobs, "later": "1"}),
                            dict(receipts=dict.fromkeys(units[:-1], "receipt")),
                            dict(receipts={**state["receipts"], units[43]: "changed"}),
                            dict(receipts={**state["receipts"], "later": "receipt"})]:
                with self.assertRaises(ValueError):
                    panel.cutoff(dict(state, **changes))
        with self.assertRaises(ValueError):
            p.unit_for("SRR5441788", "mintx-v3")

    def test_importer_requires_exact_archive_version_only_for_pinned_release(self):
        old = 'matches!(version, "12" | "12.0")'
        self.assertEqual(panel.import_source("a"+old+"b"),
                         'aif name == "bacteria_odb12" && date == "2026-05-22" '
                         '{ version == "12.1" } else { '+old+' }b')
        for source in ["", old+old]:
            with self.assertRaises(ValueError):
                panel.import_source(source)

    def test_bacterial_recount_requires_native_inventory_and_hit_ids(self):
        ids = {str(i) for i in range(116)}
        summary = dict(set="full", mintx_version="0.5.1", estimator=p.ESTIMATOR, lineage="bacteria_odb12",
                       creation_date="2026-05-22", source_sha256=panel.SHA, genetic_code=11, transcripts=5, n=116)
        for k, n in zip("CSDFM", (2, 1, 1, 1, 113), strict=True):
            summary[k], summary[k+"_pct"] = str(n), f"{100*n/116:.4f}"
        hits = dict(S="a", D="b;c", F="d", M="")
        statuses = "SDF"+"M"*113
        markers = [dict(marker_id=str(i), full_status=k, full_hit_ids=hits[k], estimator=p.ESTIMATOR)
                   for i, k in enumerate(statuses)]
        calls = {}
        result = p.recount(summary, markers, ids, 11, 5, calls=calls)
        self.assertEqual((result["C"], result["D_pct"], result["M"]), (2, "0.8621", 113))
        self.assertEqual(calls, {str(i): k for i, k in enumerate(statuses)})
        for changes in [dict(C=1), dict(F_pct="0.0000"), dict(genetic_code=1), dict(n=125),
                        dict(lineage="bacteria_odb12.2"), dict(source_sha256=p.LINEAGE_SHA),
                        dict(creation_date=p.DATE), dict(transcripts=4), dict(mintx_version="0.3.11")]:
            with self.assertRaises(ValueError):
                p.recount(dict(summary, **changes), markers, ids, 11, 5)
        for bad in [markers[:-1], markers[:-1]+markers[:1], [dict(markers[0], marker_id="116"), *markers[1:]],
                    [dict(markers[0], full_hit_ids=""), *markers[1:]]]:
            with self.assertRaises(ValueError):
                p.recount(summary, bad, ids, 11, 5)

    def test_bacterial_scores(self):
        expr = dict(eligible=9, short_cds=3, ambiguous=2)
        q = dict(records=5, eligible=9, recovered=7, recovery=7/9, short_cds_recovered=2,
                 chimera_candidates=1, chimera_rate=.2, excluded_ambiguous=2, partial=None,
                 bases=1500, n50=400, short=2, genome_paf_sha256="paf",
                 properly_paired=9_500_000, properly_paired_fraction=.95)
        self.assertEqual(panel.cds_fields(q, expr)["proper_pct"], "95.00000")
        self.assertNotIn("proper_pct", panel.cds_fields(q, expr, remapped=False))
        for changes in [dict(recovered=8), dict(eligible=10), dict(short_cds_recovered=0),
                        dict(short_cds_recovered=4), dict(excluded_ambiguous=1), dict(chimera_candidates=2),
                        dict(partial=0), dict(properly_paired=0)]:
            with self.assertRaises(ValueError):
                panel.cds_fields(dict(q, **changes), expr)
        local = {k: v for k, v in q.items() if not k.startswith("proper")}
        panel.checked_full(local, dict(quality=q))
        for k in local:
            with self.assertRaises(ValueError):
                panel.checked_full(dict(local, **{k: "changed"}), dict(quality=q))

    def test_frozen_cds_rules_with_archived_eligibility(self):
        # Only the FASTA reader dependency is absent in the small project copy.
        # Exercise the real BED/PAF parsers and scorer on controlled lengths.
        lengths = dict(pair=600, copy=300, half1=150, half2=150, origin=200, split=400)

        def read_fasta(path):
            lines = iter(path.read_text().splitlines())
            for header, seq in zip(lines, lines, strict=True):
                yield header.removeprefix(">"), "", seq

        with patch.dict(sys.modules, evaluate_real_rnaseq_assemblies=SimpleNamespace(read_fasta=read_fasta)):
            import prokaryotic_recovery as pro
        original = pro.eligible

        def hit(query, start, size, offset, chrom="a"):
            return (f"{query}\t{lengths[query]}\t{start}\t{start+size}\t+\t{chrom}\t1500\t{offset}\t"
                    f"{offset+size}\t{size}\t{size}\t60\ttp:A:P\tcg:Z:{size}=\n")

        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp)/"assembly.fa"
            fasta.write_text("".join(f">{name}\n{'A'*length}\n" for name, length in lengths.items()))
            bed, paf = Path(tmp)/"cds.bed", Path(tmp)/"genome.paf"
            bed.write_text("a\t100\t400\tx\na\t400\t700\ty\na\t700\t1000\tz\n"
                           "a\t1400\t1500\tc\na\t0\t100\tc\nb\t0\t200\toff\n")
            paf.write_text(hit("pair", 0, 600, 100)+hit("copy", 0, 300, 100)+hit("half1", 0, 150, 700)
                           + hit("half2", 0, 150, 850)+hit("origin", 0, 100, 1400)+hit("origin", 100, 100, 0)
                           + hit("split", 0, 200, 1000)+hit("split", 200, 200, 0, "b"))
            expr = dict(eligible=4, short_cds=1, ambiguous=0)
            q, hashes = panel.score_cds(pro, fasta, bed, paf, ["a"], list("cxyz"), expr)
            self.assertEqual((q["recovered"], q["short_cds_recovered"], q["chimera_candidates"]), (3, 1, 1))
            self.assertEqual(hashes["recovered_ids_sha256"], p.digest(plan.encode(list("cxy"))))
            for ids in ["cxy", "cxyy", "cxyw", "cxyzq"]:
                with self.assertRaises(ValueError):
                    panel.score_cds(pro, fasta, bed, paf, ["a"], list(ids), expr)
            self.assertIs(pro.eligible, original)


class Release(unittest.TestCase):
    def setUp(self):
        self.full = load_table("bacteria")
        self.selected = load_table("bacteria_selected")
        self.info = r.read(p.EVIDENCE/"phase1_bacteria.json")

    def test_history_and_inventory(self):
        index = r.read(p.EVIDENCE/"phase1_panel.json")
        parents = load_table("completeness") + self.full
        self.assertEqual(index["jobs"], {x["run"]+"-"+x["tool"]: x["job"] for x in parents})
        self.assertEqual(set(index["jobs"]), set(list(plan.jobs(p.FROZEN))[18:66]))
        self.assertEqual(len(set(index["jobs"].values())), 48)
        self.assertEqual(index["asof"], panel.ASOF)
        for domain, runs in [("eukaryotes", panel.RUNS), ("bacteria", panel.BACTERIA)]:
            cohort = index[domain]
            self.assertEqual(tuple(cohort["matched_runs"]), runs)
            self.assertEqual((cohort["full"], cohort["selected"]), (4*len(runs), 3*len(runs)))
        self.assertEqual(len(index["sha256"]), 8)
        for name, digest in index["sha256"].items():
            self.assertEqual(p.sha(p.EVIDENCE/name), digest)
        for name in ("completeness", "longest", "representatives", "bacteria"):
            info = r.read(p.EVIDENCE/("phase1_"+name+".json"))
            self.assertEqual(info["asof"], "2026-12-26T10:01:34+09:00")
            self.assertEqual(info["cutoff"], index["cutoff"])
            self.assertEqual(info["files"], index["files"])
        self.assertEqual(index["cutoff"], dict(limit=66, archived=66, controls=18, accepted=True,
                         last="SRR24874357-translig", job="137281507",
                         snapshot_sha256="3aab32857d78b37d0eef01057938e3241e7ae98ea1cefc38cc2045e591cfd8b1"))
        for stem, count, digest in (
                ("completeness", 24, "8ceb19e8178d9b34325960ac803e3eee8475a189048e04304a671c75e93c7ab3"),
                ("longest", 18, "277b0baaec34fa9919571469205fa143c97c4eef15d02d48e5c380effb936be8")):
            data = (p.EVIDENCE/("phase1_"+stem+".tsv")).read_bytes().splitlines(keepends=True)
            self.assertEqual(p.digest(b"".join(data[:count+1])), digest)

    def test_native_summary_digests(self):
        # Mintx 0.5.1 scores each FASTA independently. Its sole "full" row
        # compares the calls to themselves, so only diagonal transitions occur.
        states = "SDFM"
        fields = "C S D F M C_pct S_pct D_pct F_pct M_pct".split()
        header = "set estimator lineage creation_date source_sha256 genetic_code transcripts n".split()
        header += fields + ["complete_lost", "to_missing"]
        header += [f"{a}_to_{b}" for a in states for b in states] + ["mintx_version"]
        for x in load_table("completeness") + load_table("longest") + self.full + self.selected:
            with self.subTest(run=x["run"], tool=x["tool"]):
                date = panel.DATE if x["run"] in panel.BACTERIA else p.DATE
                values = ["full", x["estimator"], x["lineage"], date, x["lineage_sha256"],
                          x["genetic_code"], x["records"], x["n"]]
                values += [x[k] for k in fields] + ["0", "0"]
                values += [x[a] if a == b else "0" for a in states for b in states] + [p.VERSION]
                summary = "\t".join(header) + "\n" + "\t".join(values) + "\n"
                self.assertEqual(p.digest(summary.encode()), x["summary_sha256"])

    def test_bacterial_inputs_and_non_marker_measurements_are_unchanged(self):
        updated = {"lineage", "lineage_sha256", "n", "native_status", "summary_sha256", "marker_sha256",
                   *"CSDFM", *(k+"_pct" for k in "CSDFM")}
        for rows, digest in [(self.full, "97c3e75258ce2edcd2efcace81a9e0e0a647bac7b57e24bf119e51e2cec0cc56"),
                             (self.selected, "75f9000fabcd6d667c69c76326fa4ec6e077fe54765e27a3a104505d2e7bbbdf")]:
            original = [{k: v for k, v in x.items() if k not in updated} for x in rows]
            self.assertEqual(p.digest(plan.encode(original)), digest)
        self.assertEqual(p.digest(plan.encode([self.info["inputs"], self.info["selected"]["traces"]])),
                         "276acdfcf7d689ac7959d117f69d0bcdc8caeb2db3bcf66895379d80973d1f40")

    def test_all_bacterial_rows_and_traces(self):
        info = self.info
        self.assertEqual((info["native_status"], info["exit_code"], info["attempts"]), ("ok", 0, 28))
        self.assertEqual((info["hmm_count"], info["n"], info["genetic_code"]), (116, 116, 11))
        self.assertEqual(info["lineage_md5"], "a00b520c960409e7ffa01252e09cb733")
        self.assertEqual(info["lineage_sha256"], "8e727319e5692650c9998416458bd2b69f432b8658f9eb4e5a1aef623b7150a6")
        self.assertEqual(info["lineage_url"], "https://busco-data.s3.amazonaws.com/lineages/bacteria_odb12.2026-05-22.tar.gz")
        self.assertEqual(info["source_sha256"], p.SOURCE)
        self.assertEqual(info["version"], p.VERSION)
        self.assertEqual(info["index"]["sha256"], panel.INDEX_SHA)
        self.assertEqual(info["index"]["importer_source_sha256"], panel.IMPORT_SOURCE)
        self.assertNotEqual(panel.IMPORT_SOURCE, p.SOURCE)
        self.assertEqual(p.digest(plan.encode(info["marker_ids"])),
                         "d8100b0faa3b01ef6922d1116db690dd922c7a06a6a678246a10a9f46cf5ead6")
        cohort = r.read(p.EVIDENCE/"phase1_panel.json")["bacteria"]
        self.assertEqual(cohort["marker_calls"], 3248)
        for k in ("lineage", "lineage_sha256", "n", "genetic_code"):
            self.assertEqual(cohort[k], info[k])
        panel.check_calls(self.full+self.selected, info)
        parents = {(x["run"], x["tool"]): x for x in self.full}
        self.assertEqual(parents["SRR24874357", "translig"]["job"], "137281507")
        traces = {(x["run"], x["tool"]): x for x in info["selected"]["traces"]}
        self.assertEqual(len(traces), 12)
        for stem, rows, meta, tools in [("bacteria", self.full, info, p.TOOLS),
                                       ("bacteria_selected", self.selected, info["selected"], l.DERIVED.values())]:
            path = p.EVIDENCE/("phase1_"+stem+".tsv")
            self.assertEqual(meta["tsv_sha256"], p.sha(path))
            self.assertEqual(meta["marker_calls"], 116*len(rows))
            self.assertEqual(meta["status_counts"], dict(ok=len(rows)))
            self.assertEqual(tuple(meta["matched_runs"]), panel.BACTERIA)
            self.assertEqual([(x["run"], x["tool"]) for x in rows], [(r, t) for r in panel.BACTERIA for t in tools])
            for x in rows:
                run, tool = x["run"], x["tool"]
                source = info["inputs"][run]
                self.assertEqual(list(x), panel.FIELDS)
                self.assertFalse(set(x) & {"partial", "f1", "f1_95", "targets", "matches"})
                self.assertEqual(x["reference_comparison"], p.BACTERIA[run]["reference_comparison"])
                self.assertEqual((x["trial"], x["status"], x["genetic_code"]), ("3", "ok", "11"))
                self.assertEqual(x["lineage_sha256"], panel.SHA)
                self.assertEqual((x["lineage"], x["n"], x["native_status"]), ("bacteria_odb12", "116", "ok"))
                calls = info["calls"][run+"-"+tool]
                self.assertRegex(calls, "^[SDFM]{116}$")
                for k in "CSDFM":
                    count = calls.count(k) if k != "C" else calls.count("S")+calls.count("D")
                    self.assertEqual(int(x[k]), count)
                    self.assertEqual(x[k+"_pct"], f"{100*count/116:.4f}")
                for k in ("eligible", "short_cds"):
                    self.assertEqual(int(x[k]), source["expression"][k])
                self.assertEqual(source["expression"]["eligible_sha256"], source["eligible_sha256"])
                self.assertEqual(int(x["excluded_ambiguous"]), source["expression"]["ambiguous"])
                self.assertEqual(set(source["references"]), {"cds.bed", "genomic.fna.gz"})
                for count, denom, pct in [("recovered", "eligible", "recovery_pct"),
                                          ("short_cds_recovered", "short_cds", "short_recovery_pct"),
                                          ("chimera_candidates", "records", "chimera_pct")]:
                    self.assertAlmostEqual(float(x[pct]), 100*int(x[count])/int(x[denom]), places=5)
                for field in ("assembly_sha256", "genome_paf_sha256", "summary_sha256", "marker_sha256"):
                    self.assertRegex(x[field], "^[0-9a-f]{64}$")
                if tool in p.TOOLS:
                    for field in ("zip_sha256", "report_sha256", "receipt_sha256"):
                        self.assertRegex(x[field], "^[0-9a-f]{64}$")
                    for field in ("seconds", "peak_rss_bytes", "sampled_group_rss_bytes"):
                        self.assertGreater(float(x[field]), 0)
                    self.assertAlmostEqual(float(x["proper_pct"]), int(x["properly_paired"])/100000)
                    proof = source["full_replays"][tool]
                else:
                    self.assertTrue(all(not x[k] for k in (*l.RESOURCES, "properly_paired", "proper_pct")))
                    proof = traces[run, tool]
                    parent = parents[run, proof["parent_tool"]]
                    self.assertEqual(l.DERIVED[proof["parent_tool"]], tool)
                    self.assertEqual(proof["trial"], int(parent["trial"]))
                    self.assertEqual(proof["parent_records"], int(parent["records"]))
                    self.assertEqual(proof["parent_bases"], int(parent["bases"]))
                    self.assertEqual(proof["records"], int(x["records"]))
                    self.assertEqual(parent["assembly_sha256"], proof["parent_assembly_sha256"])
                    self.assertEqual(int(parent["records"])-int(x["records"]), proof["removed"])
                    self.assertEqual(x["assembly_sha256"], proof["assembly_sha256"])
                    self.assertEqual(x["genome_paf_sha256"], proof["genome_paf_sha256"])
                    if tool == p.REP:
                        self.assertEqual(proof["primary_sha256"], parent["assembly_sha256"])
                        self.assertEqual(proof["assembler_sha256"], info["replay_binary_sha256"])
                        self.assertEqual(proof["selection_code"], 11)
                        self.assertEqual(proof["selection_starts"], "table")
                        self.assertRegex(proof["map_sha256"], "^[0-9a-f]{64}$")
                    else:
                        self.assertEqual(proof["bases"], int(x["bases"]))
                for k in ("recovered_ids_sha256", "chimera_ids_sha256"):
                    self.assertRegex(proof[k], "^[0-9a-f]{64}$")

    def test_last_species_longest_marker_changes(self):
        calls = self.info["calls"]
        before = calls["SRR24874357-rnaspades"]
        after = calls["SRR24874357-rnaspades-longest"]
        changes = [a+b for a, b in zip(before, after, strict=True) if a != b]
        self.assertCountEqual(changes, ["DM"]*22+["SM"]*7+["DS"]*13+["FM"]*2)

    def test_mixed_lineage_and_incomplete_calls_cannot_enter_comparisons(self):
        for rows in (self.full, self.selected):
            for change in [dict(n="125"), dict(lineage="bacteria_odb12.2"), dict(lineage_sha256=p.LINEAGE_SHA),
                           dict(genetic_code="1"), dict(native_status=""), dict(estimator="other"),
                           dict(summary_sha256=""), dict(marker_sha256=""), dict(C="0"), dict(D_pct="0")]:
                bad = [dict(rows[0], **change)] + rows[1:]
                with self.subTest(change=change), self.assertRaises(ValueError):
                    if rows is self.full:
                        panel.bacterial_compare(bad, self.selected)
                    else:
                        panel.bacterial_compare(self.full, bad)
        key = next(iter(self.info["calls"]))
        for value in ["", "X"*116, "M"*116, self.info["calls"][key][1:]]:
            bad = dict(self.info, calls={**self.info["calls"], key: value})
            with self.assertRaises(ValueError):
                panel.check_calls(self.full+self.selected, bad)

    def test_separate_tables_and_matched_means(self):
        body = (plan.ROOT/p.FILES[2]).read_text().split("<!-- results -->")[1].strip()
        self.assertEqual(body, panel.tables(load_table("completeness"), load_table("longest"),
                                           self.full, self.selected))
        groups = [b.splitlines() for b in body.split("\n\n") if b.startswith("|")]
        self.assertEqual([len(g)-2 for g in groups], [4, 3, 32, 24, 4, 3, 16, 12])
        for i, g in enumerate(groups[4:]):
            self.assertTrue(all(x.count("|") == g[0].count("|") for x in g))
            self.assertEqual("群 RSS" in g[0], i % 2 == 0)
            self.assertTrue(g[0].endswith("|C %|S %|D %|F %|M %|" if i < 2 else "|C|S|D|F|M|"))
            self.assertEqual(sum("SRR24874357†" in line for line in g), (0, 0, 4, 3)[i])
        for full, subsets, n in [(self.full, self.selected, 4),
                                 (self.full[:-3]+self.full[-2:], self.selected[:-2]+self.selected[-1:], 3)]:
            runs, totals, reduced = panel.bacterial_compare(full, subsets)
            self.assertEqual(tuple(runs), panel.BACTERIA[:n])
            for summary, rows, keys in [(totals, full, panel.FULL_MEANS), (reduced, subsets, panel.MEANS)]:
                for tool, values in summary.items():
                    matched = [x for x in rows if x["tool"] == tool and x["run"] in runs]
                    for k in keys:
                        self.assertAlmostEqual(values[k], sum(float(x[k]) for x in matched)/n)
                    for k in panel.TOTALS:
                        self.assertEqual(values[k], sum(int(x[k]) for x in matched))
        for bad in (self.selected[1:], self.selected*2, [dict(self.selected[0], seconds="1"), *self.selected[1:]]):
            with self.assertRaises(ValueError):
                panel.bacterial_compare(self.full, bad)
