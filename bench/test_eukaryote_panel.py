"""Offline regression tests for the prospective panel and its CLI."""
import json
import subprocess
import sys
import unittest

if __package__:
    from . import eukaryote_panel as panel
else:
    import eukaryote_panel as panel


LEGACY = ["SRR12023559", "SRR8306012", "SRR9945457", "SRR26924267", "SRR31059543", "SRR10584696"]
CORE = ["SRR12023559", "SRR8306012", "SRR26924267", "SRR31059543", "SRR32903297", "DRR351377"]
ANIMALS = ["SRR32903297", "DRR351377", "SRR2029856"]
EXTENDED = LEGACY + ["SRR6475615", "SRR32097004"] + ANIMALS


class PanelTests(unittest.TestCase):
    def setUp(self):
        self.rows = panel.read_tsv(panel.PANEL)
        self.candidates = panel.read_tsv(panel.CANDIDATES)
        self.lock = json.loads(panel.LOCK.read_bytes())

    def cli(self, *args):
        result = subprocess.run([sys.executable, "-B", panel.__file__, *args],
                                cwd=panel.DOCS, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "")
        return result.stdout

    def test_views(self):
        views = dict(core=CORE, extended=EXTENDED, animals=ANIMALS, legacy=LEGACY)
        for view, runs in views.items():
            with self.subTest(view=view):
                self.assertEqual(self.cli(view), "".join(run + "\n" for run in runs))
                records = json.loads(self.cli(view, "--json"))
                self.assertEqual([r["run"] for r in records], runs)

    def test_execution_metadata(self):
        records = json.loads(self.cli("extended", "--json"))
        ena = {c["run_accession"]: c for c in self.candidates}
        refs = {s["run"]: s["accession"] for s in self.lock["samples"] if s["group"] == "eukaryote"}
        refs.update(SRR32903297="GCF_000001635.27", DRR351377="GCF_000001215.4",
                    SRR2029856="GCF_052040795.2")
        self.assertEqual(self.lock["methods"], ["mintx-v3", "rnaspades", "translig", "rnabloom"])
        self.assertEqual([r["run"] for r in records if r["core"] and r["multicellular"]],
                         ["SRR12023559", "SRR32903297", "DRR351377"])
        for row in records:
            run = row["run"]
            with self.subTest(run=run):
                self.assertEqual({k: row[k] for k in ena[run]}, ena[run])
                self.assertEqual(row["gcf"], refs[run])
                self.assertEqual(row["accession"], refs[run])
                self.assertEqual((row["target_pairs"], row["nested_pairs"], row["seed"]),
                                 (5_000_000, 1_000_000, 20261221))
                if run in ANIMALS:
                    self.assertEqual(row["planned_trials"], 1)
                    self.assertEqual(row["methods"], self.lock["methods"])
                else:
                    self.assertNotIn("planned_trials", row)

    def test_invalid_panel(self):
        for field, value in (("run", "SRR8306012"), ("run", "SRR27930027"),
                             ("scientific_name", "Oryza sativa"), ("gcf", "GCF_034140825.2"),
                             ("legacy", "0"), ("phase1", "0"), ("animal", "1"),
                             ("multicellular", "0"), ("core", "yes"), ("seed", "42"),
                             ("target_pairs", "1000000"), ("nested_pairs", "5000000")):
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                rows = [dict(self.rows[0], **{field: value}), *self.rows[1:]]
                panel.validate(rows, self.candidates, self.lock)
        self.rows[-1]["gcf"] = "GCF_052040795.1"
        with self.assertRaises(ValueError):
            panel.validate(self.rows, self.candidates, self.lock)

    def test_same_count_core_swap(self):
        self.rows[-2]["core"], self.rows[-1]["core"] = "0", "1"
        with self.assertRaisesRegex(ValueError, "core"):
            panel.validate(self.rows, self.candidates, self.lock)

    def test_missing_or_ambiguous_candidate(self):
        others = [r for r in self.candidates if r["run_accession"] != "DRR351377"]
        with self.assertRaisesRegex(ValueError, "missing"):
            panel.validate(self.rows, others, self.lock)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            panel.validate(self.rows, self.candidates * 2, self.lock)

    def test_frozen_inputs(self):
        with self.assertRaisesRegex(ValueError, "snapshot"):
            panel.read_tsv(panel.CANDIDATES, "0" * 64)
        self.lock["samples"][0]["accession"] = "GCF_034140825.2"
        with self.assertRaisesRegex(ValueError, "assembly"):
            panel.validate(self.rows, self.candidates, self.lock)

    def test_library_and_frozen_mates(self):
        rice = next(i for i, c in enumerate(self.candidates) if c["run_accession"] == "SRR12023559")
        for field, value in (("library_layout", "SINGLE"), ("library_strategy", "WGS"),
                             ("library_source", "GENOMIC"), ("r1_md5", "0" * 32),
                             ("r2_bytes", "0")):
            with self.subTest(field=field), self.assertRaises(ValueError):
                candidates = self.candidates.copy()
                candidates[rice] = dict(candidates[rice], **{field: value})
                panel.validate(self.rows, candidates, self.lock)


if __name__ == "__main__":
    unittest.main()
