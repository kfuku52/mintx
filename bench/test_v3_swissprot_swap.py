"""Offline fixtures and public evidence checks for representative swaps."""
from collections import Counter
import gzip
from pathlib import Path
import subprocess
import tempfile
import unittest

import v3_swissprot_swap as study
import v3_swissprot_swap_cds as cds
import v3_swissprot_swap_select as selection


class Choices(unittest.TestCase):
    def setUp(self):
        self.groups = dict(a="a", x="a", b="b", y="b")
        self.orfs = dict(a={1, 2}, x={1, 2, 3}, b={4}, y={3, 4})
        self.sizes = {i: 150 for i in range(1, 8)}
        self.proof = {i: ((99, 70, 300), "P"+str(i)) for i in self.sizes}
        self.seeds = dict(a={1, 2}, x={1, 2, 3}, b={4}, y={3, 4, 5})

    def choose(self, mode):
        return selection.choose(mode, self.groups, self.orfs, self.sizes, self.seeds, self.proof)["swaps"]

    def test_only_one_witness_needed_across_groups(self):
        for mode in study.MODES:
            self.assertEqual(self.choose(mode), {"a": "x"})

    def test_unique_neighbor_veto(self):
        self.orfs["x"].remove(2)
        self.orfs["y"].clear()
        for mode in study.MODES:
            self.assertEqual(self.choose(mode), {})

    def test_shared_dna_with_rest(self):
        self.seeds["x"].add(4)
        self.orfs["y"].clear()
        for mode in ("strict", "balanced", "orf"):
            self.assertEqual(self.choose(mode), {})
        self.assertEqual(self.choose("relaxed"), {"a": "x"})

    def test_extra_copy_veto_and_optional_variant(self):
        self.orfs["y"].clear()
        self.orfs["x"].add(4)
        for mode in study.MODES:
            self.assertEqual(self.choose(mode), {})
        self.orfs["x"] = {1, 3, 5}
        self.proof[5] = self.proof[2]
        self.assertEqual(self.choose("strict"), {})
        self.assertEqual(self.choose("balanced"), {"a": "x"})

    def test_control_ignores_annotations(self):
        self.proof.clear()
        self.assertEqual(self.choose("orf"), {"a": "x"})
        self.assertEqual(self.choose("strict"), {})

    def test_same_target_does_not_count_as_novel(self):
        self.proof[3] = self.proof[1]
        self.assertFalse(self.choose("relaxed"))

    def test_copy_threshold_crossings(self):
        counts = Counter({1: 1, 2: 2, 3: 1, 4: 3})
        self.assertEqual(selection.delta({1, 2, 4}, {3, 5}, counts), ({5}, {1}, {3}, {2}))

    def test_order_content_and_one_per_group(self):
        full = dict(a="A", x="X", b="B", y="Y")
        rep = dict(a="A", b="B")
        selection.validate(full, rep, self.groups, dict(x="X", b="B"), {"a": "x"})
        for out in [dict(b="B", x="X"), dict(x="Z", b="B"), dict(a="A", x="X"), dict(x="X")]:
            with self.assertRaises(ValueError):
                selection.validate(full, rep, self.groups, out, {"a": "x"})


class Files(unittest.TestCase):
    def test_standalone_extraction_and_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exe = root/"extract"
            subprocess.run(["rustc", "--edition=2021", study.BENCH/(study.STEM+".rs"), "-o", exe],
                           check=True)
            gene = "ATG"+"GCT"*49+"TGA"
            rep = ">a len=90\n"+"C"*90+"\n"
            member = f">x\n{gene}NNN{gene}\n"
            (root/"full.fa").write_text(rep+member)
            (root/"rep.fa").write_text(rep)
            (root/"map.tsv").write_text("transcript\trepresentative\tlength\torf_aa\n"
                                         "a\ta\t90\t0\nx\ta\t309\t50\n")
            subprocess.run([exe, "1", root/"full.fa", root/"map.tsv", root], check=True)
            self.assertEqual(len((root/"occ.tsv").read_text().splitlines()), 2)
            self.assertEqual((root/"query.faa").read_text(), ">q0\nM"+"A"*49+"\n")
            (root/"hits.tsv").write_text("q0\tsp|p\t90\t90\t90\t1e-20\t100\tprotein OS=Example\n")
            selection.select(root, root, "strict")
            self.assertEqual((root/"strict.fa").read_text(), member)
            (root/"map.tsv").write_text("transcript\trepresentative\tlength\na\ta\t90\nx\tx\t309\n")
            with self.assertRaises(ValueError):
                selection.catalogs(root)


class Coordinates(unittest.TestCase):
    def test_rna_ends_and_cds_ends_are_independent(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"genomic.gff.gz"
            with gzip.open(path, "wt") as f:
                for name in ("a", "b"):
                    f.write(f"chr\ts\tmRNA\t1\t102\t.\t+\t.\tID={name};Parent=g;transcript_id={name};partial=true\n")
                    f.write(f"chr\ts\texon\t1\t102\t.\t+\t.\tParent={name};partial=true\n")
                    flag = ";partial=true" if name == "b" else ""
                    f.write(f"chr\ts\tCDS\t1\t102\t.\t+\t0\tID=p{name};Parent={name}{flag}\n")
            *_, excluded, partial = cds.annotations(path, {"a", "b"})
            self.assertEqual(partial, {"a", "b"})
            self.assertEqual(excluded, {"b"})

    def test_multiexon_both_strands_and_phase(self):
        dna = "ATG"+"GCT"*34+"TGA"
        seq = "GG"+dna+"AAAA"
        genome = seq[:18]+"CCC"+seq[18:]
        n = len(genome)
        exons = [(0, 18), (21, n)]
        parts = [(2, 18, "0"), (21, n-4, "2")]
        self.assertEqual(cds.project(exons, parts, "+", genome, seq, 1), (2, len(seq)-4))
        rev = genome.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        self.assertEqual(cds.project([(n-b, n-a) for a,b in exons],
                                     [(n-b, n-a, p) for a,b,p in parts], "-", rev, seq, 1),
                         (2, len(seq)-4))
        parts[1] = (21, n-4, "1")
        self.assertEqual(cds.project(exons, parts, "+", genome, seq, 1), "gap_overlap_or_phase")
        self.assertEqual(cds.project(exons, parts, "+", genome, seq+"T", 1), "rna_mismatch")

    def test_ciliate_stop(self):
        dna = "ATG"+"TAG"*35+"TGA"
        size = len(dna)
        args = ([(0, size)], [(0, size, "0")], "+", dna, dna)
        self.assertEqual(cds.project(*args, 6), (0, size))
        self.assertEqual(cds.project(*args, 1), "invalid_cds")

    def test_cigar_scoped_to_cds_including_secondary(self):
        with tempfile.TemporaryDirectory() as tmp:
            paf = Path(tmp)/"test.paf"
            def hit(q, cigar):
                return f"{q}\t120\t0\t120\t-\tr\t120\t0\t120\t100\t120\t0\ttp:A:S\tcg:Z:{cigar}\n"
            paf.write_text(hit("a", "10X100=10X")*2+hit("b", "10=6X104=")+hit("c", "60=1I1D59="))
            spans = {"r": dict(start=10, end=110, length=120)}
            lengths = dict(a=120, b=120, c=120)
            self.assertEqual(cds.witnesses(paf, spans, lengths), {"a": {"r"}, "c": {"r"}})
            paf.write_text(hit("a", "119="))
            with self.assertRaises(ValueError):
                cds.witnesses(paf, spans, lengths)


class Evidence(unittest.TestCase):
    def test_all_catalogs_and_repeats(self):
        path = study.EVIDENCE/(study.STEM+".tsv")
        rows = study.table(path)
        manifest = study.read(path.with_suffix(".json"))
        self.assertEqual(study.sha(path), manifest["tsv_sha256"])
        self.assertEqual(study.sha(study.BENCH/(study.STEM+"_report.py")), manifest["report_sha256"])
        methods = manifest["freeze"]["methods"]
        for name, expected in methods["source"].items():
            self.assertEqual(study.sha(study.BENCH/name), expected)
        self.assertEqual(methods["search"], study.OPTIONS)
        self.assertEqual(methods["previous"], study.sha(study.OLD))
        self.assertEqual(methods["history"], study.sha(study.HISTORY))
        self.assertEqual(len(rows), len(study.RUNS)*(2+len(study.MODES)))
        for run in study.RUNS:
            sample = manifest["samples"][run]
            trials = sample["trials"]
            self.assertEqual(study.digest(trials), manifest["freeze"]["samples"][run]["trials"])
            self.assertEqual(trials["first"]["outputs"], trials["warm"]["outputs"])
            self.assertEqual(sample["freeze_sha256"], manifest["freeze_sha256"])
            data = {r["catalog"]: r for r in rows if r["run"] == run}
            self.assertEqual(set(data), {"full", "rep", *study.MODES})
            for mode, row in data.items():
                metrics = sample["scores"][mode]
                self.assertEqual(int(row["code"]), study.code(run))
                for name in ("records", "bases", "C", "D", "duplicate_cds", "cds", "short_hits",
                             "chimera", "recovered_sha256", "fasta_sha256"):
                    self.assertEqual(row[name], str(metrics[name]))
                self.assertLessEqual(int(row["D"]), int(row["C"]))
                self.assertLessEqual(int(row["duplicate_cds"]), int(row["cds"]))
                self.assertLessEqual(int(row["cds"]), int(row["targets"]))
                if mode in study.MODES:
                    self.assertEqual(row["records"], data["rep"]["records"])
                    self.assertEqual(row["fasta_sha256"], trials["first"]["outputs"][mode+".fa"])
                    self.assertEqual(int(row["swaps"]), sample["selection"][mode]["swaps"])
                for col, key in (("cds", "recovered"), ("short_hits", "small"),
                                 ("duplicate_cds", "duplicate")):
                    delta = sample["changes_from_rep"][mode][key]
                    self.assertFalse(set(delta["gained"]) & set(delta["lost"]))
                    self.assertEqual(int(row[col])-int(data["rep"][col]),
                                     len(delta["gained"])-len(delta["lost"]))
                if run in study.EUK:
                    self.assertEqual(int(row["rna_targets"]), sample["inputs"]["eligible"])
                    self.assertEqual(int(row["targets"])+sum(sample["inputs"]["exclusions"].values()),
                                     int(row["rna_targets"]))
                    self.assertLessEqual(int(row["bi95"]), int(row["bi90"]))
            for mode in ("full", "rep"):
                if run in study.BACTERIA:
                    old = study.read(study.OLD)["samples"][run]
                    self.assertEqual(sample["scores"][mode], old["scores"][mode])
                else:
                    self.assertEqual(data[mode]["fasta_sha256"], study.historical(run)[mode]["sha256"])


if __name__ == "__main__":
    unittest.main()
