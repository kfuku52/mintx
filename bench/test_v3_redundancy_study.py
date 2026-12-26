"""Offline policy, verification, scoring and paired-evidence checks."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import v3_redundancy_study as study


class StudyTests(unittest.TestCase):
    def test_measured_and_public_provenance(self):
        meta = json.loads(study.EVIDENCE.read_bytes())
        self.assertEqual(meta["snapshot"], study.MEASURED_SNAPSHOT)
        self.assertEqual(meta["driver_sha256"], study.MEASURED_DRIVER)
        self.assertEqual(study.plan.source_hash(meta["evaluator_sha256"]), study.MEASURED_EVALUATORS)
        replay = study.replay_provenance()
        self.assertEqual(meta["public_replay"], replay)
        self.assertEqual(replay["snapshot"], study.REPLAY_SNAPSHOT)
        self.assertEqual(replay["driver_sha256"], study.sha(Path(study.__file__)))
        self.assertEqual(replay["evaluator_sha256"], study.evaluator_hashes())
        changed = {k for k, v in meta["evaluator_sha256"].items() if replay["evaluator_sha256"][k] != v}
        self.assertEqual(changed, {"phase1_plan", "phase1_representatives", "evaluate_real_rnaseq_assemblies"})

    def test_reject_mixed_provenance(self):
        original = study.EVIDENCE.read_bytes()
        with tempfile.TemporaryDirectory() as tmp, patch.object(study, "EVIDENCE", Path(tmp)/"study.json"):
            for side in ("measurement", "public replay"):
                for key in ("snapshot", "driver_sha256", "evaluator_sha256"):
                    with self.subTest(side=side, key=key):
                        meta = json.loads(original)
                        dest, other = meta, meta["public_replay"]
                        if side == "public replay":
                            dest, other = other, dest
                        dest[key] = other[key]
                        study.EVIDENCE.write_bytes(study.encode(meta))
                        with self.assertRaisesRegex(ValueError, f"changed {side} provenance"):
                            study.replay_provenance()

    def test_reject_edited_replay_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"bench").mkdir()
            for name in study.evaluator_hashes():
                path = Path("bench")/(name+".py")
                (root/path).write_bytes((study.ROOT/path).read_bytes())
            with patch.object(study, "ROOT", root):
                study.replay_provenance()
                for path in (root/"bench").glob("*.py"):
                    with self.subTest(evaluator=path.name):
                        original = path.read_bytes()
                        path.write_bytes(original+b"\n")
                        with self.assertRaisesRegex(ValueError, "frozen public evaluators"):
                            study.evaluator_hashes()
                        path.write_bytes(original)
            driver = root/(study.STEM+".py")
            driver.write_bytes(Path(study.__file__).read_bytes()+b"\n")
            with patch.object(study, "__file__", str(driver)):
                with self.assertRaisesRegex(ValueError, "changed public replay provenance"):
                    study.replay_provenance()

    def test_paired_evidence(self):
        table = study.INPUTS.parent/(study.STEM+".tsv")
        meta = json.loads(table.with_suffix(".json").read_bytes())
        self.assertEqual(study.sha(table), meta["tsv_sha256"])
        self.assertEqual(study.sha(study.ROOT/study.MODULE), meta["module_sha256"])
        self.assertEqual(meta["source_sha256"], dict(base=study.BASE, candidate=study.CANDIDATE))
        self.assertEqual(meta["input_manifest_sha256"], study.INPUT_SHA)
        self.assertNotEqual(*meta["binary_sha256"].values())
        for digest in (meta["hook_sha256"], meta["cargo_lock_sha256"], meta["minimap2_sha256"],
                       *meta["binary_sha256"].values()):
            self.assertRegex(digest, "^[0-9a-f]{64}$")
        with table.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        index = {(r["run"], r["build"], r["catalog"]): r for r in rows}
        manifest = study.manifest()
        self.assertEqual(list(meta["runs"]), list(manifest))
        self.assertEqual(len(index), len(rows))
        self.assertEqual(len(rows), 4*len(manifest))
        reductions = {"SRR5285482": 4, "SRR27930027": 2}
        flags = {"SRR5285482": (8, 7), "SRR11214545": (24, 15),
                 "SRR15294172": (34, 23), "SRR27930027": (16, 9)}
        for i, (run, row) in enumerate(manifest.items()):
            data = meta["runs"][run]
            self.assertEqual(data["input_sha256"], {k: row[k] for k in (
                "r1", "r2", "salmon", "reference", "genome")})
            self.assertEqual(data["eligible_sha256"], row["eligible_sha256"])
            self.assertEqual(data["pairs"], int(row["pairs"]))
            self.assertEqual(len(data["times"]), 3)
            first = list(study.BUILDS)
            if i % 2:
                first.reverse()
            self.assertEqual(data["order"], [first, first[::-1], first])
            for pair in data["times"]:
                for build in study.BUILDS:
                    for key in ("wall_s", "cpu_s", "rss_bytes"):
                        self.assertGreater(pair[build][key], 0)
            self.assertEqual(data["timing_summary"], study.summarize(data["times"][1:]))
            if i == 0:
                self.assertEqual(*data["keep_short_fragments"].values())
            if run not in reductions:
                self.assertEqual(*data["outputs"].values())
            full = data["changes"]["full"]
            self.assertEqual(full["removed"], reductions.get(run, 0))
            self.assertEqual(full["removed"], full["removed_new_weak"])
            self.assertEqual(full["added"], 0)
            for build in study.BUILDS:
                self.assertEqual(tuple(int(index[run, build, kind]["chimera"]) for kind in study.CATALOGS),
                                 flags[run])
            for kind in study.CATALOGS:
                diff = data["changes"][kind]
                a, b = [index[run, label, kind] for label in study.BUILDS]
                self.assertFalse(diff["gene_decreases"] or diff["gene_increases"])
                for key in ("bi90", "bi95", "short", "short_hits", "low_hits", "isoform_hits",
                            "related_hits", "chimera"):
                    self.assertEqual(a[key], b[key], (run, kind, key))
                self.assertLessEqual(int(b["partial"]), int(a["partial"]))
                self.assertEqual(int(a["records"])-int(b["records"]), diff["removed"]-diff["added"])
                self.assertEqual(int(a["bases"])-int(b["bases"]), diff["removed_bases"]-diff["added_bases"])
                self.assertEqual(int(a["short"])-int(b["short"]), diff["removed_short"]-diff["added_short"])
                for key in ("bi90", "bi95"):
                    self.assertFalse(diff[key]["lost"] or diff[key]["gained"])
                    self.assertEqual(int(a[key+"_ids"])-int(b[key+"_ids"]),
                                     len(diff[key]["lost"])-len(diff[key]["gained"]))
                for q in [a, b]:
                    n, t = int(q["records"]), int(q["targets"])
                    self.assertEqual(t, int(row["eligible"]))
                    self.assertTrue(0 <= int(q["bi95"]) <= int(q["bi90"]) <= min(n, t))
                    self.assertTrue(0 <= int(q["partial"]) <= n-int(q["bi90"]))
                    self.assertTrue(0 <= int(q["chimera"]) <= n)
                    for field in ("rna_paf_sha256", "genome_paf_sha256"):
                        self.assertRegex(q[field], "^[0-9a-f]{64}$")
                    self.assertEqual(q["fasta_sha256"], data["outputs"][q["build"]][kind+".fa"])
                    for key in ("bi90", "bi95"):
                        self.assertAlmostEqual(float(q[key+"_f1_pct"]), 200*int(q[key])/(n+t))
                    for key in ("low", "short", "isoform", "related"):
                        self.assertTrue(0 <= int(q[key+"_hits"]) <= int(q[key+"_targets"]) <= t)

    def test_isolated_stage_fails_closed(self):
        marker = "#[derive(Clone, Copy)]"
        branch = """if eukaryote && n != long.sequence.len() {
            return None;
        }"""
        original = f"{marker}\nstruct Placement;\n{branch}\n"
        for malformed in (marker, branch, original+branch, marker+original):
            with self.assertRaisesRegex(ValueError, "unexpected redundancy hook"):
                study.hook(malformed)

        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            root, tree = work/"fixture", work/"candidate"
            source = root/study.HOOK
            (root/study.MODULE).parent.mkdir(parents=True)
            source.write_text(original)
            (root/study.MODULE).write_text("// fixture")
            (root/"Cargo.toml").write_text('version = "1"')
            (root/"Cargo.lock").write_text("version = 4")
            with patch.object(study, "ROOT", root), patch.object(study.plan, "ROOT", root):
                files = study.plan.source_files()
                module = files.pop(study.MODULE)
                base = study.plan.source_hash(files)
                files[study.MODULE] = module
                files[study.HOOK] = study.digest(study.hook(original).encode())
                candidate = study.plan.source_hash(files)
                with patch.multiple(study, BASE=base, CANDIDATE=candidate):
                    self.assertEqual(study.stage(work), candidate)
                    self.assertEqual(source.read_text(), original)
                    hooked = (tree/study.HOOK).read_text()
                    self.assertEqual(hooked.count('path = "redundancy/study.rs"'), 1)
                    self.assertEqual(hooked.count("self.weak_subwalk("), 1)
                    self.assertNotIn(branch, hooked)
                    (tree/study.MODULE).write_text("changed")
                    with self.assertRaisesRegex(ValueError, "expected overlay"):
                        study.verify_tree(tree)
                    (root/study.MODULE).write_text("changed")
                    with self.assertRaisesRegex(ValueError, "frozen candidate"):
                        study.verify_tree(tree)
                    (root/"Cargo.toml").write_text('version = "2"')
                    with self.assertRaisesRegex(ValueError, "expected supplied baseline"):
                        study.sources()

    def test_plant_genome_is_checked_and_does_not_replace_fly(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genome = root/"TAIR10.fa.gz"
            genome.write_bytes(b"wrong genome")
            for run, row in study.manifest().items():
                path = study.inputs(root, run, genome)["genome"]
                if run == study.FLY:
                    self.assertEqual(path.name, "Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa")
                else:
                    self.assertEqual(path, genome)
                    with self.assertRaisesRegex(ValueError, "changed genome"):
                        study.validate(dict(genome=path), row)

    def test_reject_changed_input_or_repeat(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"mate"
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "changed r1"):
                study.validate(dict(r1=path), dict(r1="old", run="x"))
        for name in (*study.OUTPUTS.values(), "non_time_report"):
            with self.assertRaises(ValueError):
                study.check_outputs({name: "old"}, {name: "changed"})

    def test_multi_matching_excludes_cross_gene_queries(self):
        genes = dict(x="a", y="a", z="b")
        edges = dict(one={"x", "y"}, two={"x"}, ambiguous={"y", "z"})
        self.assertEqual(study.gene_matches(edges, genes), {"a": 2})
        changes = study.turnover(dict(bi90={"x", "z"}, bi95={"x"}),
                                 dict(bi90={"y", "z"}, bi95=set()), {"low": {"x"}})
        self.assertEqual(changes["bi90"]["gained"], ["y"])
        self.assertEqual(changes["bi95"]["lost_by_group"]["low"], ["x"])

    def test_related_requires_eligible_different_genes_and_bilateral_coverage(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"self.paf"
            path.write_text("".join(f"x\t120\t0\t108\t+\t{t}\t120\t0\t{span}\t103\t108\t60\n"
                                    for t, span in [("y", 108), ("z", 108), ("w", 107), ("v", 108)]))
            genes = dict(x="1", y="1", z="2", w="3", v="4")
            self.assertEqual(study.related_ids(path, set("xyzw"), genes), {"x", "z"})


if __name__ == "__main__":
    unittest.main()
