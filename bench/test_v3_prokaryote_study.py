"""Offline checks for matched bacterial catalogs and overlap diagnostics."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import v3_prokaryote_study as study


class Study(unittest.TestCase):
    def test_tandem_is_not_an_independent_graph_witness(self):
        walks = {"a": [1, 2, 2], "b": [1, 3], "c": [3, 1]}
        lengths = {"a": 610, "b": 605, "c": 600}
        self.assertEqual(study.graph_opportunity(walks, lengths, {"a": ["x", "y"]}),
                         dict(long_walks=2, all_segments_shared=1, long_multi=1, shared_multi=0))

    def test_spelled_context_needs_a_real_unbroken_overlap(self):
        middle = b"TAAGTAAGTAATTACTTACTTA".ljust(600, b"C")
        q = b"G"*90 + middle + b"A"*100
        left, right = q[:690], q[90:]

        def catalog(a, b):
            return b"|".join([a, study.reverse(a), b, study.reverse(b)])

        self.assertEqual(study.context(q, catalog(left, study.reverse(right))), "tiled")
        self.assertEqual(study.context(q, catalog(q, right)), "whole")
        self.assertEqual(study.context(q, catalog(left[:-1], right)), "uncovered")
        self.assertEqual(study.context(q, catalog(left, right[:-1])), "uncovered")
        open_frame = q.replace(middle, b"C"*600)
        self.assertEqual(study.context(open_frame, catalog(open_frame[:690], open_frame[90:])), "uncovered")

    def test_multiple_cds_and_origin_keep_independent_witnesses(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bed, paf, fa = root/"cds.bed", root/"genome.paf", root/"query.fa"
            bed.write_text("chr\t900\t1000\ta\nchr\t0\t100\ta\nchr\t100\t400\tb\nchr\t400\t501\tc\n")
            fa.write_text(">one\n"+"T"*500+"\n>two\n"+"G"*300+"\n>three\n"+"A"*101+"\n")
            paf.write_text("one\t500\t0\t100\t+\tchr\t1000\t900\t1000\t100\t100\t60\tcg:Z:100=\n"
                           "one\t500\t100\t500\t+\tchr\t1000\t0\t400\t400\t400\t60\tcg:Z:400=\n"
                           "two\t300\t0\t300\t-\tchr\t1000\t100\t400\t300\t300\t20\tcg:Z:300=\n"
                           "three\t101\t0\t101\t+\tchr\t1000\t400\t501\t101\t101\t19\tcg:Z:101=\n")
            ids = ["a", "b", "c"]
            lengths = {"one": 500, "two": 300, "three": 101}
            hits, small = study.incidences(lengths, bed, paf, ["chr"], ids)
            self.assertEqual(hits, {"one": {"a", "b"}, "two": {"b"}})
            self.assertEqual(small, {"a", "c"})
            self.assertEqual(study.multiplicity(hits), dict(multi=1, overlapping_multi=1,
                             essential_multi=1, duplicate_cds=1, incidences=3))
            q, trace = study.panel.score_cds(study.worker.pro, fa, bed, paf, ["chr"], ids,
                                            dict(eligible=3, short_cds=2, ambiguous=0))
            self.assertEqual((q["recovered"], q["short_cds_recovered"]), (2, 1))
            self.assertEqual(trace["recovered_ids_sha256"], study.plan.digest(study.plan.encode(["a", "b"])))

    def test_equal_counts_can_hide_short_cds_or_complete_marker_losses(self):
        before = dict(recovered=["a", "x"], small=["a"], calls={"m": "D", "n": "M"})
        after = dict(recovered=["b", "x"], small=["b"], calls={"m": "F", "n": "S"})
        delta = study.turnover(before, after)
        self.assertEqual(delta["small"], dict(lost=["a"], gained=["b"]))
        self.assertEqual(delta["recovered"], delta["small"])
        self.assertEqual(delta["marker_changes"], {"m": "DF", "n": "MS"})
        with self.assertRaises(ValueError):
            study.turnover(before, dict(after, calls={"m": "S"}))

    def test_repeat_only_allows_timing_changes(self):
        first = dict(binary_sha256="a", input_sha256="b", stats={"k": "25"},
                     outputs={k: k for k in study.OUTPUTS})
        study.repeat_check(first, dict(first, seconds=1, outputs={**first["outputs"], "report.tsv": "time"}))
        for k in study.OUTPUTS:
            if k != "report.tsv":
                with self.assertRaises(ValueError):
                    study.repeat_check(first, dict(first, outputs={**first["outputs"], k: "changed"}))
        with self.assertRaises(ValueError):
            study.repeat_check(first, dict(first, stats={"k": "31"}))

    def test_candidate_is_isolated(self):
        # Only the four edit sites in the 0.7.0 baseline matter, independent of current Rust.
        text = """use super::{Extender};
        for query in order {
            index[&query.segment.index()]
                    .iter()
                    .find_map(|&hit| self.redundancy(paths, query, hit, eukaryote));
        }
        let mut reasons = rejected.into_iter();"""
        enabled = study.activate(text)
        self.assertTrue(enabled.startswith('#[path = "prokaryote.rs"]\nmod prokaryote;\n\nuse super::{'))
        self.assertIn("if !eukaryote {\n            self.overlapping_units(", enabled)
        self.assertIn("pinned[hit.id] = true", enabled)
        for bad in (enabled, text.replace("use super::", ""), text + "\n        for query in order {"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                study.activate(bad)

    def test_frozen_rejects_modified_public_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            for module, attr in ((study, "PRIOR"), (study.plan, "LOCK")):
                original = getattr(module, attr)
                changed = Path(tmp)/original.name
                changed.write_bytes(original.read_bytes() + b" ")
                with self.subTest(name=original.name), patch.object(module, attr, changed):
                    with self.assertRaises(ValueError):
                        study.frozen()


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = study.p.EVIDENCE/(study.STEM+".tsv")
        cls.meta = study.r.read(cls.path.with_suffix(".json"))
        with cls.path.open() as f:
            reader = csv.DictReader(f, delimiter="\t")
            cls.fields = reader.fieldnames
            cls.rows = list(reader)

    def test_recorded_and_public_hashes(self):
        m = self.meta
        recorded = m.copy()
        replay = recorded.pop("public_replay")
        self.assertEqual(study.plan.digest(study.plan.encode(recorded)),
                         "233428deba02a82694364dbeeaf759da3fb1fda3600a11be081098880251a0db")
        self.assertEqual(replay["commit"], study.replay.PUBLIC_COMMIT)
        self.assertEqual(replay["base_files_sha256"], study.replay.BASE_FILES_SHA)
        self.assertEqual(replay["source_helper_sha256"], study.sha(Path(study.replay.__file__)))
        self.assertEqual(m["lock_sha256"], study.replay.MEASURED_LOCK)
        self.assertEqual(replay["changes"], {
            "bench/v3_prokaryote_study.py": dict(recorded_sha256=m["driver_sha256"],
                                                public_sha256=study.sha(Path(study.__file__))),
            "docs/evidence/phase1_lock.json": dict(recorded_sha256=m["lock_sha256"],
                                                  public_sha256=study.sha(study.plan.LOCK)),
            "docs/evidence/v3_redundancy.json": dict(recorded_sha256=study.MEASURED_PRIOR,
                                                    public_sha256=study.sha(study.PRIOR)),
        })

    def test_matched_models_builds_and_inputs(self):
        study.frozen()
        m = self.meta
        self.assertEqual(m["tsv_sha256"], study.sha(self.path))
        self.assertEqual(m["worker_sha256"], study.sha(Path(study.worker.__file__)))
        self.assertEqual(m["lineage"], study.p.BACTERIAL_DB._asdict())
        self.assertEqual(m["tools"]["bacterial_index_sha256"], study.panel.INDEX_SHA)
        self.assertEqual(m["estimator"], study.p.ESTIMATOR)
        self.assertEqual(m["tools"]["scorer_sha256"], m["binaries_sha256"]["base"])
        self.assertEqual(m["baseline_commit"], study.BASE)
        self.assertEqual(m["source_sha256"], dict(base=study.SOURCE, candidate=study.CANDIDATE))
        self.assertEqual(m["candidate_files"], study.CANDIDATE_FILES)
        self.assertEqual(m["candidate_files"][study.EXPERIMENT], study.sha(study.plan.ROOT/study.EXPERIMENT))
        for key in ("source_sha256", "binaries_sha256"):
            self.assertEqual(len(set(m[key].values())), 2)
        self.assertEqual((m["pairs"], m["threads"], m["seed"], m["genetic_code"]), (5000000, 3, 20261221, 11))
        self.assertEqual(m["options"], study.OPTIONS)
        self.assertEqual(m["minimap2_source_sha256"], study.panel.l.MM_SOURCE)
        self.assertEqual(tuple(m["inputs"]), study.RUNS)
        prior = study.r.read(study.PRIOR)["inputs"]
        for run, inputs in m["inputs"].items():
            for k in ("mates_sha256", "references", "accession", "eligible_sha256", "qc_receipt_sha256",
                      "command_sha256", "eligible", "reference_comparison"):
                self.assertEqual(inputs[k], prior[run][k])

    def test_all_paired_cells_and_turnover(self):
        self.assertEqual(self.fields, study.FIELDS)
        cells = {(r["run"], r["catalog"], r["build"]): r for r in self.rows}
        self.assertEqual((len(cells), len(self.rows)), (16, 16))
        for run in study.RUNS:
            meta = self.meta["inputs"][run]
            for kind in ("full", "rep"):
                old, new = [cells[run, kind, b] for b in study.BUILDS]
                delta = meta["comparisons"][kind]
                for row in (old, new):
                    build = meta["builds"][row["build"]]
                    self.assertEqual(build["outputs"][kind+".fa"], row["fasta_sha256"])
                    self.assertEqual(int(row["targets"]), meta["eligible"])
                    self.assertTrue(0 <= int(row["short_hits"]) <= int(row["short_targets"]) <= int(row["targets"]))
                    self.assertTrue(int(row["short_hits"]) <= int(row["cds"]) <= int(row["targets"]))
                    self.assertTrue(0 <= int(row["D"]) <= int(row["C"]) <= int(row["n"]) == 116)
                    self.assertTrue(0 <= int(row["essential_multi"]) <= int(row["overlapping_multi"])
                                    <= int(row["multi"]) <= int(row["records"]))
                    self.assertGreaterEqual(int(row["incidences"]), int(row["cds"])+int(row["duplicate_cds"]))
                    for col in study.FIELDS:
                        if col.endswith("_sha256"):
                            self.assertRegex(row[col], r"^[a-f0-9]{64}$")
                    for stage in ("first", "repeat"):
                        for metric in ("seconds", "cpu_seconds", "rss_bytes"):
                            val = build[stage][metric]
                            self.assertGreater(val, 0)
                            field = metric if stage == "first" else "repeat_"+metric
                            self.assertEqual(row[field], str(val) if kind == "full" else "")
                for key, count, digest in (("recovered", "cds", "recovered_sha256"),
                                           ("small", "short_hits", "short_sha256")):
                    plus, minus = delta[key]["gained"], delta[key]["lost"]
                    self.assertEqual(len(plus)-len(minus), int(new[count])-int(old[count]))
                    self.assertEqual(not (plus or minus), new[digest] == old[digest])
                    self.assertFalse(set(plus) & set(minus))
                for key, statuses in (("C", "SD"), ("D", "D")):
                    change = sum((b in statuses)-(a in statuses) for a, b in delta["marker_changes"].values())
                    self.assertEqual(change, int(new[key])-int(old[key]))
                self.assertEqual(int(old["records"])-int(new["records"]), delta["removed"]-delta["added"])
                self.assertEqual(delta["removed"], delta["whole"]+delta["tiled"]+delta["uncovered"])
                if kind == "full":
                    self.assertEqual(delta["removed"], meta["removed"]["contained"]+meta["removed"]["incomplete"])
                    self.assertEqual((delta["added"], delta["uncovered"], delta["removed_short"]), (0, 0, 0))

    def test_baseline_scoring_matches_fragment_panel(self):
        with (study.p.EVIDENCE/"v3_fragment_recovery.tsv").open() as f:
            prior = {(x["run"], x["catalog"]): x for x in csv.DictReader(f, delimiter="\t")
                     if x["build"] == "final"}
        for row in self.rows:
            if row["build"] == "base":
                original = prior[row["run"], row["catalog"]]
                for k in ("fasta_sha256", "genome_paf_sha256", "recovered_sha256", "summary_sha256",
                          "marker_sha256", "cds", "short_hits", "C", "D", "chimera"):
                    self.assertEqual(original[k], row[k])

    def test_negative_result_keeps_the_lost_id_and_its_surviving_witnesses(self):
        for run, data in self.meta["inputs"].items():
            full, rep = (data["comparisons"][kind] for kind in ("full", "rep"))
            for result in (full, rep):
                self.assertEqual(result["small"], dict(lost=[], gained=[]))
                self.assertEqual(result["marker_changes"], {})
            self.assertEqual(full["recovered"], dict(lost=[], gained=[]))
            self.assertEqual(rep["recovered"]["gained"], [])
            lost = data["representative_losses"]
            self.assertEqual(sorted(lost), rep["recovered"]["lost"])
            if run == "SRR24874357":
                self.assertEqual(lost, {"cds-WP_161270218.1": dict(
                    bases=3264, prior_representatives=["tx2084"],
                    surviving_full_to_rep={"tx1017": "tx114", "tx5872": "tx114", "tx6069": "tx114"})})
                self.assertEqual((rep["removed"], rep["added"], rep["uncovered"]), (1, 1, 1))
            else:
                self.assertFalse(lost)


if __name__ == "__main__":
    unittest.main()
