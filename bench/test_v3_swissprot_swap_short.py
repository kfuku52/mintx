"""Offline tests for the bacterial short-ORF follow-up."""
from pathlib import Path
import tempfile
import unittest

import v3_swissprot_swap_short as short


class Peptides(unittest.TestCase):
    def test_start_threshold_reverse_and_breaks(self):
        for start, aa in (("ATG", "M"), ("GTG", "V"), ("TTG", "L")):
            dna = "TGA" + start + "GCT"*29 + "TAG"
            reverse = dna.translate(short.protein.COMPLEMENT)[::-1]
            for sequence in (dna, "AA"+reverse):
                self.assertIn(aa+"A"*29, short.protected(short.frames(sequence)))
        self.assertFalse(short.protected(["*M"+"A"*28+"*", "*M"+"A"*16+"*M"+"A"*20]))
        frame = next(short.frames("TAGATG"+"GCT"*20+"NNN"+"GCT"*15+"TAA"))
        self.assertFalse(short.protected([frame]))

    def test_partial_ends_and_internal_start(self):
        a, b = "A"*30, "M"+"Q"*30
        self.assertEqual(short.protected([a+"*"+a+"*"+b]), {a, b})
        self.assertEqual(short.protected([a+b]), {a+b, b})
        self.assertFalse(short.protected(["*"+a+"*"]))

    def test_continuous_exact_coverage(self):
        peptide = "ACDEFGHIKLMNPQRSTVWY"*4
        for n in (30, 31, 39, 40, 79):
            p = peptide[:n]
            width = (9*n+9)//10
            for i in range(n-width+1):
                self.assertTrue(short.covered(p, "X"+p[i:i+width]+"Z"))
            for bad in (p[:width-1], p[:15]+"*"+p[15:], p[:15]+"Y"+p[15:]):
                self.assertFalse(short.covered(p, bad))
            self.assertTrue(short.covered(p, p[5:-5]+"*"+p))

    def test_simultaneous_veto_rechecks_witnesses(self):
        p, q = "M"+"A"*29, "Q"*30
        queries = {"a": (p, {p}), "b": (q, {q})}
        incoming = {"a": "V"*30, "b": p}
        self.assertEqual(short.veto(queries, "", incoming), (set(), [{"b": [30]}, {"a": [30]}]))
        self.assertEqual(short.veto(queries, q, incoming), ({"a", "b"}, []))
        self.assertEqual(short.veto(queries, "", {"a": p[:15], "b": p[15:]+q}),
                         ({"b"}, [{"a": [30]}]))

    def test_whole_record_veto_and_original_order(self):
        dna = "ATG"+"GCT"*29+"TAA"
        def record(name, seq):
            return len(seq), (name+" description\n"+seq+"\n").encode()
        full = {k: record(k, seq) for k, seq in
                (("x", dna), ("y", dna), ("a", dna), ("b", dna+"NNN"+"C"*120))}
        rep = {k: full[k] for k in ("a", "b")}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"test.fa"
            result, _ = short.trial(full, rep, dict(x="a", y="b", a="a", b="b"),
                                    dict(a="x", b="y"), path)
            self.assertEqual(result["swaps"], {"a": "x"})
            self.assertEqual(path.read_bytes(), b">"+full["x"][1]+b">"+full["b"][1])


class Evidence(unittest.TestCase):
    def test_frozen_subset_and_turnover(self):
        panel = short.panel
        main = short.read(panel.EVIDENCE/(panel.STEM+".json"))
        data = short.read(panel.EVIDENCE/(short.NAME+".json"))
        lock = data["freeze"]
        self.assertEqual(lock["methods"]["original"], main["freeze_sha256"])
        for key, module in (("helper", short), ("translation", short.protein), ("report", short.report)):
            self.assertEqual(lock["methods"][key], short.sha(Path(module.__file__)))
        self.assertEqual(set(lock["samples"]), set(short.BACTERIA))
        self.assertEqual(set(data["samples"]), set(short.BACTERIA))
        for run, sample in data["samples"].items():
            initial = main["samples"][run]
            frozen = lock["samples"][run]
            metrics = sample["metrics"]
            self.assertEqual(sample["freeze_sha256"], panel.digest(lock))
            self.assertEqual(frozen["fasta_sha256"], metrics["fasta_sha256"])
            self.assertEqual(len(frozen["balanced"]), initial["selection"]["balanced"]["swaps"])
            self.assertLessEqual(frozen["swaps"].items(), frozen["balanced"].items())
            vetoes = [tx for group in frozen["missing_aa_by_round"] for tx in group]
            self.assertCountEqual(vetoes, frozen["balanced"].keys()-frozen["swaps"].keys())
            self.assertLessEqual(metrics["D"], metrics["C"])
            for mode in ("rep", "balanced"):
                base = initial["scores"][mode]
                change = sample["vs_"+mode]
                for key in ("records", "targets", "short_targets", "n"):
                    self.assertEqual(metrics[key], base[key])
                for key, name in (("cds", "recovered"), ("short_hits", "small"),
                                  ("duplicate_cds", "duplicate")):
                    ids = change[name]
                    self.assertFalse(set(ids["gained"]) & set(ids["lost"]))
                    self.assertEqual(metrics[key]-base[key], len(ids["gained"])-len(ids["lost"]))
                for side in ("gained", "lost"):
                    self.assertLessEqual(set(change["small"][side]), set(change["recovered"][side]))
                for key, statuses in (("C", "SD"), ("D", "D")):
                    pairs = change["marker_changes"].values()
                    self.assertEqual(metrics[key]-base[key],
                                     sum((b in statuses)-(a in statuses) for a, b in pairs))


if __name__ == "__main__":
    unittest.main()
