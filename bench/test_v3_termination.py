"""Offline checks of the termination audit and frozen paired evidence."""
from collections import Counter
import gzip
from pathlib import Path
import tempfile
import unittest

import phase1_worker
import v3_termination as t


def alignment(q, target, qspan=90, tspan=90, block=100, matches=95):
    return f"{q}\t100\t0\t{qspan}\t-\t{target}\t100\t0\t{tspan}\t{matches}\t{block}\t60\n"


class Hits(unittest.TestCase):
    def test_any_eligible_hit_per_sequence(self):
        refs = {"a": "A", "b": "A", "c": "C", "d": "G", "e": "T"}
        with tempfile.TemporaryDirectory() as tmp:
            paf = Path(tmp)/"hits.paf"
            paf.write_text(alignment("shared", "a") + alignment("shared", "c")
                           + alignment("weak", "d", matches=94) + alignment("small", "d", block=99)
                           + alignment("partial", "d", tspan=89) + alignment("long", "e", qspan=89)
                           + alignment("excluded", "other"))
            a, ax = t.hit_sets(phase1_worker, paf, refs)
            self.assertEqual(set(a), {"A", "C"})
            self.assertEqual(set(ax), {"T"})
            self.assertEqual(phase1_worker.oto.summarize(paf, set(refs))["bi90"]["one_to_one"], 1)
            paf.write_text(alignment("renamed", "b") + alignment("new", "d"))
            b, _ = t.hit_sets(phase1_worker, paf, refs)
            self.assertEqual(t.turnover(a.keys(), b.keys(), {"C", "G"}),
                             dict(gained=1, lost=1, regained=1, retained=1, new_hits=1, new_losses=1))

    def test_do_not_pool_libraries(self):
        first = t.turnover({"A"}, {"C"}, {"A", "C"})
        second = t.turnover({"C"}, {"A"}, {"A"})
        self.assertEqual(Counter(first)+Counter(second),
                         dict(gained=2, lost=2, retained=2, regained=1, new_hits=1))

    def test_a_lost_target_can_be_embedded_on_the_other_strand(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            (dest/"eligible.json").write_text('["x", "y"]')
            with gzip.open(dest/"rna.fna.gz", "wt") as out:
                out.write(">x\n"+"A"*100+"\n>y\n"+"C"*100+"\n")
            for name in ("prior", "current", "candidate"):
                root = dest/name
                root.mkdir()
                if name == "current":
                    paf = ("q\t120\t20\t120\t-\tx\t100\t0\t100\t100\t100\t60\n"
                           "q\t120\t0\t120\t+\ty\t100\t0\t100\t100\t100\t60\n")
                    seq = "C"*20+"T"*100
                else:
                    paf, seq = alignment("q", "x"), "A"*100
                (root/"full.paf").write_text(paf)
                (root/"full.fa").write_text(">q\n"+seq+"\n")
            counts, rows = t.audit(phase1_worker, dest, "test", "full")
            self.assertEqual(counts["regained"], 1)
            loss, = [x for x in rows if x["change"] == "loss"]
            self.assertEqual((loss["left"], loss["right"], loss["prior_offset"],
                              loss["candidate_offset"], loss["also_bilateral"]), (20, 0, 20, 20, 1))


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root = t.p.EVIDENCE
        cls.meta = t.r.read(root/"v3_termination.json")
        cls.rows = t.f.read_table(root/"v3_termination.tsv")
        cls.audit = t.f.read_table(root/"v3_termination_audit.tsv")

    def test_manifest(self):
        m = self.meta
        self.assertEqual(m["files"], t.FILES)
        self.assertEqual(len(m["files"]), len(set(m["files"])))
        self.assertTrue(all(not Path(name).is_absolute() and ".." not in Path(name).parts for name in m["files"]))
        self.assertEqual((m["supplied_head"], m["base"]), (t.HEAD, t.BASE))
        self.assertEqual((m["pairs"], m["threads"], m["seed"], m["quant"]), (5000000, 4, 20261221, False))
        self.assertEqual(m["freeze"]["development"], [t.DEV])
        self.assertEqual(len(set(m["freeze"]["binaries"].values())), 3)
        self.assertEqual(m["tools"]["scorer_sha256"], m["freeze"]["binaries"]["current"])
        self.assertEqual(m["lineage"], t.p.EUK_DB.sha256)
        self.assertEqual(m["minimap2_source"], t.panel.l.MM_SOURCE)
        self.assertEqual(m["fragment_evidence"], t.sha(t.p.EVIDENCE/"v3_fragment_recovery.tsv"))
        self.assertEqual(set(m["tables"]), {"v3_termination.tsv", "v3_termination_audit.tsv"})
        for name, table in m["tables"].items():
            path = t.p.EVIDENCE/name
            self.assertEqual((t.sha(path), len(t.f.read_table(path))), (table["sha256"], table["rows"]))
            header, *rows = path.read_bytes().splitlines()
            self.assertTrue(header.startswith(b"run\t") and not header.endswith(b"\t"))
            self.assertTrue(all(x.count(b"\t") == header.count(b"\t") and not x.endswith(b"\t")
                                for x in rows))

    def test_paired_cells(self):
        info, previous = t.archived()
        cells = {(r["run"], r["catalog"], r["build"]): r for r in self.rows}
        self.assertEqual(len(cells), 32)
        self.assertEqual(len(self.rows), len(cells))
        for run in t.p.PANEL:
            data, source = self.meta["inputs"][run], info["inputs"][run]
            self.assertEqual(data["mates"], source["mates_sha256"])
            self.assertEqual(data["eligible"], source["eligible_sha256"])
            self.assertEqual(data["references"], source["references"])
            self.assertEqual(data["input_sha256"], info["runs"][run]["final"]["first"]["input_sha256"])
            for kind in ("full", "rep"):
                now, new = (cells[run, kind, label] for label in t.BUILDS)
                prior = previous[run, "baseline", kind]
                old = previous[run, "final", kind]
                self.assertEqual(now["prior_fasta_sha256"], prior["fasta_sha256"])
                self.assertEqual(now["prior_paf_sha256"], prior["rna_paf_sha256"])
                self.assertEqual(now["prior_matches"], prior["matches"])
                for key in ("fasta_sha256", "rna_paf_sha256", "genome_paf_sha256", "marker_sha256",
                            "summary_sha256", "matches", "matches95", "short_hits", "partial", "chimera"):
                    self.assertEqual(now[key], old[key])
                for key in ("gained", "lost"):
                    self.assertEqual(new[key], old[key+"_sequences"])
                for row in (now, new):
                    self.assertEqual(row, t.f.rates(dict(row)))
                    self.assertEqual(row["targets"], old["targets"])
                    self.assertEqual(row["n"], "125")
                    self.assertLessEqual(int(row["D"]), int(row["C"]))
                    self.assertLessEqual(int(row["matches95"]), int(row["matches"]))
                    self.assertEqual(row["bi95_f1_pct"],
                                     f'{200*int(row["matches95"])/(int(row["targets"])+int(row["records"])):.8f}')
                    self.assertEqual(row["duplicates"], "0")
                    self.assertEqual(float(row["repeat_seconds"] or 0) > 0, kind == "full")
                    self.assertEqual(int(row["repeat_rss_bytes"] or 0) > 0, kind == "full")

    def test_turnover_recounts(self):
        self.assertEqual(len({(x["run"], x["rna_sha256"]) for x in self.audit}), len(self.audit))
        groups = Counter(x["change"] for x in self.audit)
        self.assertEqual((groups["loss"], groups["gain"]), (50, 218))
        for row in self.rows:
            if (row["build"], row["catalog"]) != ("candidate", "full"):
                continue
            subset = [x for x in self.audit if x["run"] == row["run"]]
            abc = [{x["rna_sha256"] for x in subset if x[k] == "1"} for k in ("prior", *t.BUILDS)]
            for key, value in t.turnover(*abc).items():
                self.assertEqual(int(row[key]), value)
            self.assertEqual(sum(x["change"] == "earlier_overhang" for x in subset), int(row["repaired"]))
        dev = [x for x in self.audit if x["change"] == "loss" and x["run"] == t.DEV]
        self.assertEqual(len(dev), 38)
        self.assertTrue(all(int(x["votes"]) >= 4 and x["also_bilateral"] == "0" for x in dev))
        self.assertEqual(sum(100*int(x["genome_span"]) >= 95*int(x["current_length"]) for x in dev), 35)

    def test_coverage_recovery_and_exact_shortening_are_distinct(self):
        repaired = [x for x in self.audit if x["change"] == "earlier_overhang"]
        self.assertEqual(len(repaired), 52)
        self.assertTrue(all(x["also_bilateral"] == "0" and
                            int(x["candidate_length"]) < int(x["current_length"]) for x in repaired))
        self.assertEqual(sum(int(x["candidate_offset"]) >= 0 for x in repaired), 47)
        lost = [x for x in self.audit if x["current"] == "1" and x["candidate"] == "0"]
        self.assertEqual(len(lost), 16)
        self.assertTrue(all(int(x["candidate_offset"]) >= 0 and
                            10*int(x["candidate_target_span"]) < 9*int(x["length"]) for x in lost))


if __name__ == "__main__":
    unittest.main()
