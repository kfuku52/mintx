"""Offline checks of the fragment diagnosis, study inputs and all comparison cells."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase1_worker
import v3_fragment_recovery as f


def paf_line(q, t, qlen, qspan, length, start, end):
    return f"{q}\t{qlen}\t0\t{qspan}\t+\t{t}\t{length}\t{start}\t{end}\t95\t100\t60\n"


class DiagnosisTests(unittest.TestCase):
    def test_partial_is_a_query_property_and_turnover_is_a_target_property(self):
        with tempfile.TemporaryDirectory() as directory:
            before, after = (Path(directory)/s for s in ("before", "after"))
            before.write_text(paf_line("a", "gain", 100, 100, 200, 0, 100)
                              + paf_line("b", "gain", 100, 100, 200, 100, 200)
                              + paf_line("c", "lose", 100, 100, 100, 0, 100)
                              + paf_line("c", "gain", 100, 100, 200, 0, 100)
                              + paf_line("d", "lose", 100, 100, 100, 0, 100)
                              + paf_line("e", "outside", 100, 100, 100, 0, 100))
            after.write_text(paf_line("x", "gain", 200, 180, 200, 0, 180)
                             + paf_line("y", "lose", 150, 100, 100, 0, 100))
            ids = {"gain", "lose"}
            partial, bilateral = f.hits(phase1_worker, before, ids)
            self.assertEqual(set(partial), {"a", "b"})
            self.assertEqual(set(bilateral), {"c", "d"})
            ref = Path(directory)/"rna.fa"
            ref.write_text(">gain\n"+"A"*200+"\n>lose\n"+"C"*100+"\n")
            changed = f.transitions(phase1_worker, before, after, ids, ref)
            for key in ("gained", "lost", "lost_extra", "from_multiple", "from_partial"):
                self.assertEqual(changed[key], 1)
            self.assertEqual(changed["lost_partial"], 0)
            self.assertEqual(changed["lost_sequences"], 1)

    def test_identical_rna_ids_are_not_sequence_losses(self):
        with tempfile.TemporaryDirectory() as directory:
            a, b, refs = (Path(directory)/s for s in ("a", "b", "rna.fa"))
            refs.write_text(">x\n"+"G"*100+"\n>y\n"+"G"*100+"\n")
            a.write_text(paf_line("tx1", "x", 100, 100, 100, 0, 100))
            b.write_text(paf_line("tx2", "y", 100, 100, 100, 0, 100))
            changed = f.transitions(phase1_worker, a, b, {"x", "y"}, refs)
            self.assertEqual((changed["lost"], changed["gained"], changed["exchanged_ids"]), (1, 1, 1))
            self.assertEqual((changed["lost_sequences"], changed["gained_sequences"]), (0, 0))

    def test_pair_must_add_bases_and_gap_does_not_count(self):
        a = dict(query="a", tstart=0, tend=100, matches=100)
        b = dict(a, query="b", tstart=150, tend=250)
        self.assertIsNone(f.complementary([a, dict(a, query="c", tstart=2)]))
        self.assertIsNone(f.complementary([a, dict(b, query="a")]))
        self.assertEqual(f.complementary([a, b])[0][:2], (200, 250))
        self.assertEqual(f.complementary([dict(a, tend=170), b])[0][:2], (250, 250))

    def test_ambiguous_routes_and_orientation(self):
        edges = {1: {2, 3}, 2: {-4}, -4: {1}}
        votes = {1: {2: 8, 3: 2, -4: 3}}
        seq = {1: "A"*60, 2: "C"*30, 3: "G"*32, 4: "T"*65}
        self.assertEqual(f.trace(1, seq, edges, votes, 25, 4), [1, 2, -4])
        self.assertFalse(f.trace(1, seq, edges, votes, 25, None))
        votes[1][3] = 8
        self.assertFalse(f.trace(1, seq, edges, votes, 25, 4))
        self.assertEqual(f.reaches(edges, 1, -4), 2)
        self.assertEqual(f.reaches(edges, 1, 6), 0)
        self.assertEqual(f.reverse([1, 2, -4]), [4, -2, -1])
        self.assertEqual(f.oriented_seq(seq, -4), "A"*65)


class RestorationTests(unittest.TestCase):
    def setUp(self):
        self.work = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.root = self.work/"candidate"
        baseline = {"Cargo.toml": "manifest\n", "Cargo.lock": "lock\n", "src/lib.rs": "unchanged\n",
                    f.PATHS: "keep\nold\n", "tests/cli_v3.rs": "original test\n"}
        candidate = {**baseline, f.NEW: "new file\n", f.PATHS: "added\nkeep\nnew\n",
                     "tests/cli_v3.rs": "original test\nadded test\n"}
        for name, content in candidate.items():
            path = self.root/name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content)
        self.edits = {f.PATHS: [[0, 1, ""], [2, 3, "old\n"]], "tests/cli_v3.rs": [[1, 2, ""]]}
        self.files = {name: f.plan.digest(content.encode()) for name, content in baseline.items()}
        self.enterContext(patch.object(f.plan, "ROOT", self.root))
        self.enterContext(patch.object(f, "FINAL", f.plan.source_hash(f.plan.source_files())))
        self.enterContext(patch.object(f, "BASE", f.plan.source_hash(self.files)))

    def test_restore_exact_baseline(self):
        dest = self.work/"saved"
        self.assertEqual(f.restore(dest, self.edits), self.files)
        with patch.object(f.plan, "ROOT", dest):
            self.assertEqual(f.plan.source_files(), self.files)

    def test_reject_unrelated_source_change_before_copying(self):
        (self.root/"src/lib.rs").write_text("changed\n")
        dest = self.work/"saved"
        with self.assertRaisesRegex(ValueError, "wrong candidate source"):
            f.restore(dest, self.edits)
        self.assertFalse(dest.exists())

    def test_reject_incomplete_reverse_edits(self):
        self.edits[f.PATHS].pop()
        with self.assertRaisesRegex(ValueError, "baseline reconstruction"):
            f.restore(self.work/"saved", self.edits)

    def test_build_rejects_test_only_drift_before_compiling(self):
        # source_hash excludes tests/, so build must also compare the full map.
        (self.root/"tests/cli_v3.rs").write_text("changed test\nadded test\n")
        evidence = dict(baseline_files=self.files, baseline_edits=self.edits)
        (self.work/"v3_fragment_recovery.json").write_bytes(f.plan.encode(evidence))
        with patch.object(f.p, "EVIDENCE", self.work), patch.object(f.subprocess, "run") as run:
            with self.assertRaisesRegex(ValueError, "different supplied copy"):
                f.build(self.work)
            run.assert_not_called()


class EvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = f.p.EVIDENCE
        cls.meta = f.r.read(cls.root/"v3_fragment_recovery.json")
        cls.rows = f.read_table(cls.root/"v3_fragment_recovery.tsv")

    def test_provenance_and_restoration(self):
        m = self.meta
        self.assertEqual(next(iter(m)), "files")
        self.assertEqual(m["files"], f.FILES)
        for name in f.FILES:
            self.assertFalse(Path(name).is_absolute())
            self.assertTrue((f.plan.ROOT/name).is_file(), name)
        self.assertEqual(m["driver_sha256"], f.sha(Path(f.__file__)))
        self.assertEqual(m["measured_driver_sha256"],
                         "6e600e9ba900077ec4379671803a7c8bfcdaf59d6320a1ed6cf303284b92a319")
        self.assertEqual(m["source_sha256"], dict(baseline=f.BASE, final=f.FINAL))
        self.assertEqual(m["freeze"]["source"], f.FINAL)
        self.assertEqual(f.plan.source_hash(m["baseline_files"]), f.BASE)
        # Pin the complete reconstruction inputs, including tests/ and the reverse edits.
        self.assertEqual(f.plan.digest(f.plan.encode([m["baseline_files"], m["baseline_edits"]])),
                         "121d1cf8304a0009f1a7689276ebc5c8e9dd39b1ac405c8b48899e22cac78247")
        self.assertEqual(m["freeze"]["executable"], m["binaries_sha256"]["final"])
        self.assertEqual(m["freeze"]["reserved"], list(f.RUNS[:2]))
        self.assertFalse(set(f.DEV) & set(m["freeze"]["reserved"]))
        self.assertEqual(len(set(m["binaries_sha256"].values())), 3)
        self.assertEqual(m["phase1"]["manifest"], f.sha(self.root/"phase1_panel.json"))
        self.assertEqual(m["phase1"]["snapshot"], f.panel.SNAPSHOT)
        self.assertEqual(m["phase1"]["package"], f.campaign.PACKAGE)
        self.assertEqual(m["bacterial_index_sha256"], f.panel.INDEX_SHA)
        for name, digest in m["scoring_sources"].items():
            self.assertEqual(digest, f.sha(f.plan.ROOT/"bench"/name))
        tables = {Path(name).name for name in f.FILES if name.endswith(".tsv")}
        self.assertEqual(set(m["tables"]), tables)
        for name, info in m["tables"].items():
            self.assertEqual(info["sha256"], f.sha(self.root/name))
            self.assertEqual(info["rows"], len(f.read_table(self.root/name)))

    def test_table_writer_keeps_records_last(self):
        for name in ("recovery", "panel", "selected"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory:
                path = self.root/f"v3_fragment_{name}.tsv"
                rows = f.read_table(path)
                self.assertEqual(list(rows[0])[-1], "records")
                self.assertTrue(all(row["records"] for row in rows))
                self.assertFalse(any(line.endswith(b"\t") for line in path.read_bytes().splitlines()))
                # Exercise the writer with records before the optional fields.
                output = Path(directory)/path.name
                f.write_table(output, [{"records": row["records"], **row} for row in rows])
                self.assertEqual(output.read_bytes(), path.read_bytes())

    def test_both_catalogs_and_repeats(self):
        m = self.meta
        self.assertEqual((m["pairs"], m["seed"], m["threads"]), (5000000, 20261221, 4))
        self.assertEqual(list(m["runs"]), list(f.RUNS))
        self.assertEqual(len(self.rows), 48)
        cells = {(x["run"], x["build"], x["catalog"]): x for x in self.rows}
        for run in f.RUNS:
            inputs = m["inputs"][run]
            self.assertEqual(inputs["raw_sha256"], [x["sha256"] for x in f.p.SAMPLES[run]["raw"]])
            self.assertEqual(len(set(inputs["mates_sha256"])), 2)
            self.assertEqual(set(m["runs"][run]["repeat_order"]), set(f.BUILDS))
            for build in f.BUILDS:
                data = m["runs"][run][build]
                first, warm = data["first"], data["repeat"]
                f.v.compare(warm, first)
                self.assertEqual(first["binary_sha256"], m["binaries_sha256"][build])
                for kind in ("full", "rep"):
                    row = cells[run, build, kind]
                    self.assertEqual(row["fasta_sha256"], first["outputs"][kind+".fa"])
                    self.assertEqual(int(row["targets"]), inputs["targets"])
                    self.assertEqual(row, f.rates(dict(row)))
                    self.assertLessEqual(int(row["D"]), int(row["C"]))
                    self.assertLessEqual(int(row["C"]), int(row["n"]))
                    self.assertLessEqual(int(row["short_hits"]), int(row["short_targets"]))
                    if kind == "full":
                        self.assertEqual(float(row["seconds"]), first["seconds"])
                        self.assertEqual(int(row["rss_bytes"]), first["rss_bytes"])
                        self.assertEqual(float(row["repeat_seconds"]), warm["seconds"])
                        self.assertEqual(int(row["repeat_rss_bytes"]), warm["rss_bytes"])
                    else:
                        self.assertEqual(row["seconds"], "")
                        self.assertLessEqual(int(row["records"]), int(cells[run, build, "full"]["records"]))
                    if run in f.p.BACTERIA:
                        self.assertEqual(row["matches"], "")
                        self.assertEqual(row["partial"], "")
                        for k in ("cds", "short_hits", "recovered_sha256", "marker_sha256", "fasta_sha256"):
                            self.assertEqual(row[k], cells[run, "baseline", kind][k])
                    else:
                        self.assertEqual(row["cds"], "")
                        self.assertLessEqual(int(row["matches95"]), int(row["matches"]))
                        if build == "final":
                            self.assertLessEqual(int(row["from_multiple"]), int(row["from_partial"]))
                            self.assertLessEqual(int(row["from_partial"]), int(row["gained"]))
                            self.assertLessEqual(int(row["lost_extra"])+int(row["lost_partial"]), int(row["lost"]))

    def test_archived_cells_and_selection_are_separate(self):
        for selected, name, labels in [(False, "panel", 4), (True, "selected", 3)]:
            a, b = ("longest", "bacteria_selected") if selected else ("completeness", "bacteria")
            parents = f.read_table(self.root/f"phase1_{a}.tsv")+f.read_table(self.root/f"phase1_{b}.tsv")
            observed = f.read_table(self.root/f"v3_fragment_{name}.tsv")
            self.assertEqual(len(observed), labels*12)
            expected = f.comparison(self.rows, parents, selected)
            self.assertEqual([{k: str(row.get(k, "")) for k in observed[0]} for row in expected], observed)
            with self.assertRaises(ValueError):
                f.comparison(self.rows, parents[:-1], selected)
            with self.assertRaises(ValueError):
                f.comparison(self.rows, parents+[parents[-1]], selected)
            corrupted = [dict(x, targets=-1) if x["tool"].startswith("translig") else x for x in parents]
            with self.assertRaises(ValueError):
                f.comparison(self.rows, corrupted, selected)

    def test_diagnosis_denominators(self):
        rows = f.read_table(self.root/"v3_fragment_diagnosis.tsv")
        self.assertEqual({x["run"] for x in rows}, set(f.DEV))
        for row in rows:
            before, = [x for x in self.rows if x["run"] == row["run"]
                       and x["build"] == "baseline" and x["catalog"] == "full"]
            self.assertEqual(row["partials"], before["partial"])
            self.assertEqual(int(row["span90"]), sum(int(row[k]) for k in ("shared", "reachable", "no_route8")))
            self.assertLessEqual(int(row["consistent"]), int(row["unique_link"]))
            self.assertLessEqual(int(row["fourfold"]), int(row["flank_depth"]))

    def test_loss_sensitivity(self):
        for kind in ("full", "rep"):
            saved = self.meta["sensitivity"][kind]
            self.assertEqual(set(saved["leave_one_out"]), set(f.p.PANEL))
            self.assertEqual(saved["reserved"]["runs"], list(f.RUNS[:2]))
            for group in [saved["all"], saved["outside_development"], saved["matched"],
                          saved["reserved"], *saved["leave_one_out"].values()]:
                rows = [x for x in self.rows if x["catalog"] == kind and x["run"] in group["runs"]]
                net = sum(int(x["matches"]) * (1 if x["build"] == "final" else -1) for x in rows)
                self.assertEqual(net, group["matches"])
                weight = sum(int(x["gained"])-2*int(x["lost"]) for x in rows if x["build"] == "final")
                self.assertEqual(weight, group["double_loss"])


if __name__ == "__main__":
    unittest.main()
