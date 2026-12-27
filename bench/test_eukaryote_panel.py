"""Offline regression tests for the eukaryote panel and its CLI."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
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

    def cli(self, *args, script=panel.__file__, error=None):
        result = subprocess.run([sys.executable, "-B", script, *args],
                                cwd=panel.DOCS, text=True, capture_output=True)
        if error is not None:
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertEqual(result.stdout, "")
            self.assertIn(error, result.stderr)
            return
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

    def test_summaries(self):
        header = ("panel read_pairs tool runs records matches precision_pct recall_pct "
                  "f1_pct f1_95_pct median_wall_s median_peak_rss_mib").split()
        for view, pairs, runs, mintx in (
            ("extended", "5000000", 11,
             "474866 45242 9.12775151 22.62000352 12.90650102 7.74480583 19.22400000 836.91796875"),
            ("core", "5000000", 6,
             "264184 30033 10.78835321 26.85656571 15.28635499 8.81959317 45.17300000 1144.77734375"),
            ("legacy", "5000000", 6,
             "229780 18905 7.82099302 19.84676068 11.11289097 5.89463073 29.65050000 840.08984375"),
            ("animals", "5000000", 3,
             "170472 20280 12.30644932 27.55575632 16.96235660 11.07856333 40.87600000 1921.34375000"),
            ("animals", "1000000", 3,
             "71922 7403 10.79374490 13.40516734 11.57574195 7.06325000 5.36700000 650.50390625"),
        ):
            with self.subTest(view=view, pairs=pairs):
                lines = self.cli(view, "--summary", pairs).splitlines()
                fields, *rows = csv.reader(lines, delimiter="\t")
                self.assertEqual(fields, header)
                self.assertEqual([r[:4] for r in rows],
                                 [[view, pairs, m, str(runs)] for m in self.lock["methods"]])
                self.assertEqual(rows[0][4:], mintx.split())
                if view == "extended":
                    self.assertEqual([r[4:6] for r in rows[1:]],
                                     [["463385", "36143"], ["243960", "30896"], ["456944", "37243"]])

    def test_invalid_summary_options(self):
        for view in ("core", "legacy", "extended"):
            self.cli(view, "--summary", "1000000", error="only animals")
        self.cli("animals", "--summary", "2000000", error="invalid choice")
        self.cli("animals", "--json", "--summary", "5000000", error="not allowed")

    def test_summary_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp) / "bench" / "eukaryote_panel.py"
            evidence = Path(tmp) / "docs" / "evidence"
            script.parent.mkdir()
            evidence.mkdir(parents=True)
            shutil.copy(panel.__file__, script)
            shutil.copy(panel.PANEL, script.parent)
            shutil.copy(panel.CANDIDATES, evidence.parent)
            shutil.copy(panel.LOCK, evidence)
            for args in ([], ["--json"]):
                self.assertEqual(self.cli("extended", *args, script=script), self.cli("extended", *args))
            for name in ("phase1_panel.json", "phase1_completeness.tsv",
                         "animal_extension_status.tsv", "animal_assemblies.tsv"):
                shutil.copy(panel.EVIDENCE / name, evidence)

            table = evidence / "animal_assemblies.tsv"
            rest = panel.read_tsv(table)
            trial = next(r for r in rest if r["read_pairs"] == "5000000")
            rest.remove(trial)

            def reject(error, *replacements):
                with table.open("w", newline="") as out:
                    writer = csv.DictWriter(out, fieldnames=trial, delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rest)
                    writer.writerows(replacements)
                self.cli("extended", "--summary", "5000000", script=script, error=error)

            reject("missing")
            reject("duplicate", trial, trial)
            for field, value, error in (
                ("read_pairs", "1000000", "missing"), ("read_pairs", "0", "depth"),
                ("reference", "wrong", "mismatch"), ("version", "0.7.2", "mismatch"),
                ("assembly_job", "wrong", "mismatch"), ("trial", "1", "trial"),
                ("transcripts", "0", "counts"), ("eligible_targets", "1", "targets"),
                ("bi90", "9999999", "counts"), ("bi95", "-1", "bi95"),
                ("bi95_f1_pct", "nan", "F1"), ("wall_s", "nan", "wall"),
                ("peak_rss_bytes", "0", "RSS"),
            ):
                with self.subTest(field=field, value=value):
                    reject(error, dict(trial, **{field: value}))

            shutil.copy(panel.EVIDENCE / table.name, table)
            status = evidence / "animal_extension_status.tsv"
            status.write_text(status.read_text().replace("\tok\t", "\tfailed\t"))
            self.cli("animals", "--summary", "1000000", script=script, error="failed")
            shutil.copy(panel.EVIDENCE / status.name, status)
            with (evidence / "phase1_completeness.tsv").open("ab") as out:
                out.write(b"\n")
            self.cli("extended", "--summary", "5000000", script=script, error="snapshot")
            (evidence / "phase1_panel.json").write_text("null")
            self.cli("extended", "--summary", "5000000", script=script, error="malformed")
            self.cli("animals", "--summary", "1000000", script=script)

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
