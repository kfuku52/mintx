"""Synthetic parent, selection and alignment evidence for selection_recovery."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import selection_recovery as recovery
else:
    import selection_recovery as recovery


HEADER = "transcript\tlength\tsegments\tfragment_bridges\tmean_depth\n"
SEQS = dict(a="A" * 499, b="C" * 500, c="G" * 200, n="T" * 100, x="N" * 200)


def fasta(ids):
    return "".join(f">{q}\n{SEQS[q]}\n" for q in ids)


def hit(q, target, span=None, tlen=None):
    length = len(SEQS[q])
    span = span or length
    return (f"{q}\t{length}\t0\t{span}\t+\t{target}\t{tlen or length}\t0\t{span}"
            f"\t{span}\t{span}\t0\n")


class SelectionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.full = root / "full.fa"
        self.selected = root / "selected.fa"
        self.support = root / "confidence.tsv"
        self.paf = root / "full.rna.paf"
        self.eligible = root / "eligible.json"
        self.salmon = root / "quant.sf"
        self.output = root / "report.json"
        self.inputs = self.full, self.selected, self.support, self.paf
        self.full.write_text(fasta("abcnx"))
        self.selected.write_text(fasta("ncb") + f">a description\nA\n{'A' * 498}\n")
        self.support.write_text(HEADER + "a\t499\t1\t0\t5\nb\t500\t2\t1\t4.99999999999999999\n"
                                "c\t200\t1\t0\t0\nn\t100\t1\t0\t3\nx\t200\t1\t0\t6\n")
        self.paf.write_text(hit("a", "A", 450) + hit("b", "B", 450) + hit("c", "C")
                            + hit("x", "D") + hit("a", "outside"))
        self.eligible.write_text('["A", "B", "C", "D", "E"]')
        self.salmon.write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                               "A\t499\t400\t1\t1\nB\t500\t401\t5\t1\n"
                               "C\t200\t101\t4.99999999999999999\t1\nD\t200\t101\t1\t1\n"
                               "outside\t499\t400\t0.99999999999999999\t1\nE\t200\t101\t0\t0\n")

    def cli(self, *source, module=False, output=None):
        entry = ["-m", "bench.selection_recovery"] if module else [recovery.__file__]
        return subprocess.run(
            [sys.executable, "-BS", *entry, "--full", self.full, "--selected", self.selected,
             "--support", self.support, "--paf", self.paf, "--output", output or self.output,
             *source], cwd=Path(__file__).resolve().parents[1], capture_output=True, text=True)

    def test_standalone_counts_unaligned_records_and_targets(self):
        result = self.cli("--eligible", self.eligible)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(self.output.read_text()), dict(
            records=4, targets=5, matches=3, matches95=1, F1_90=600 / 9, F1_95=200 / 9,
            short=2, depth_lt5=2, tpm1to5_targets=None, tpm1to5_matches=None))

    def test_module_salmon_boundaries(self):
        result = self.cli("--salmon", self.salmon, module=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(self.output.read_text()), dict(
            records=4, targets=4, matches=3, matches95=1, F1_90=75, F1_95=25,
            short=2, depth_lt5=2, tpm1to5_targets=3, tpm1to5_matches=2))

    def test_independent_matching_at_ties(self):
        # Only one of short a and shallow b can match A. Only c can match B or C.
        edges = [hit("a", "A", 450, 500), hit("b", "A", 450), hit("c", "B"),
                 hit("c", "C"), hit("c", "B")]
        self.salmon.write_text("TPM\tName\n5\tA\n1\tB\n2\tC\n")
        for order in (edges, reversed(edges)):
            self.paf.write_text("".join(order))
            self.assertEqual(recovery.audit(*self.inputs, salmon=self.salmon), dict(
                records=4, targets=3, matches=2, matches95=1, F1_90=400 / 7, F1_95=200 / 7,
                short=2, depth_lt5=2, tpm1to5_targets=2, tpm1to5_matches=1))

    def test_alternative_target_preserves_maximum(self):
        for target in "AB":
            self.paf.write_text(hit("a", "A", 499, 500) + hit("a", "B", 499, 500)
                                + hit("b", target))
            report = recovery.audit(*self.inputs, self.eligible)
            self.assertEqual((report["matches"], report["matches95"]), (2, 2))

    def test_rematch_low_tpm_with_exact_versioned_ids(self):
        self.paf.write_text(hit("c", "ref|tx.1") + hit("c", "ref|tx.2"))
        for first, second in ((1, 5), (5, 1)):
            self.salmon.write_text(f"Name\tTPM\nref|tx.1\t{first}\nref|tx.2\t{second}\n")
            report = recovery.audit(*self.inputs, salmon=self.salmon)
            self.assertEqual((report["targets"], report["matches"]), (2, 1))
            self.assertEqual((report["tpm1to5_targets"], report["tpm1to5_matches"]), (1, 1))
        self.eligible.write_text('["ref|tx.3"]')
        self.assertEqual(recovery.audit(*self.inputs, self.eligible)["matches"], 0)

    def test_single_hit_cutoffs_and_secondary_reverse_strand(self):
        for qe, te, matches, expected in (
                (180, 180, 171, (1, 0)), (179, 180, 171, (0, 0)), (180, 179, 171, (0, 0)),
                (190, 190, 181, (1, 1)), (189, 190, 181, (1, 0)), (190, 189, 181, (1, 0)),
                (190, 190, 180, (0, 0))):
            with self.subTest(qe=qe, te=te, matches=matches):
                self.paf.write_text(f"c\t200\t0\t{qe}\t-\tA\t200\t0\t{te}\t{matches}\t"
                                    f"{max(qe, te)}\t0\ttp:A:S\n")
                report = recovery.audit(*self.inputs, self.eligible)
                self.assertEqual((report["matches"], report["matches95"]), expected)
        for block, count in ((99, 0), (100, 1)):
            self.paf.write_text(hit("n", "A", block))
            self.assertEqual(recovery.audit(*self.inputs, self.eligible)["matches"], count)

    def test_empty_selection_or_paf(self):
        self.selected.write_text("")
        self.assertEqual(recovery.audit(*self.inputs, self.eligible), dict(
            records=0, targets=5, matches=0, matches95=0, F1_90=0, F1_95=0,
            short=0, depth_lt5=0, tpm1to5_targets=None, tpm1to5_matches=None))
        self.selected.write_text(fasta("abcn"))
        self.paf.write_text("")
        self.salmon.write_text("Name\tTPM\nA\t5\n")
        self.assertEqual(recovery.audit(*self.inputs, salmon=self.salmon), dict(
            records=4, targets=1, matches=0, matches95=0, F1_90=0, F1_95=0,
            short=0, depth_lt5=0, tpm1to5_targets=0, tpm1to5_matches=0))

    def check_invalid(self, path, values):
        original = path.read_text()
        source = dict(salmon=self.salmon) if path == self.salmon else dict(eligible=self.eligible)
        for value in values:
            with self.subTest(path=path.name, value=value[-60:]):
                path.write_text(value)
                with self.assertRaises(ValueError):
                    recovery.audit(*self.inputs, **source)
        path.write_text(original)

    def test_parent_and_selection_identity(self):
        full = self.full.read_text()
        self.check_invalid(self.full, ["", full + fasta("x"), full + ">z\n", full + ">z\n!\n"])
        self.check_invalid(self.selected, [fasta("nn"), ">lost\nT\n", ">n\n" + "A" * 100,
                                           ">a\n", ">\nA", "ACGT\n", ">a\nAX"])

    def test_support_includes_unselected_and_unaligned(self):
        support = self.support.read_text()
        row = "x\t200\t1\t0\t6\n"
        prefix = support.removesuffix(row)
        self.check_invalid(self.support, [
            support.replace("mean_depth", "depth"), prefix, support + row,
            support.replace("x\t", "z\t"), support.replace("n\t100\t1\t0\t3\n", ""),
            support.replace("n\t100", "n\t99"), prefix + "x\t200\t1\t6\n",
            prefix + "x\t200\t-1\t0\t6\n", prefix + "x\t200\t1\tbad\t6\n",
            *(prefix + f"x\t200\t1\t0\t{v}\n" for v in ("", "-1", "NaN", "inf", "bad", "1_0"))])

    def test_target_ids_and_quantification(self):
        self.check_invalid(self.eligible, [
            "[", "{}", "[]", '["A","A"]', '[""]', '["a b"]', r'["A\u0000"]', "[1]", "[[]]"])
        header = "Name\tTPM\n"
        good = header + "A\t1\n"
        self.check_invalid(self.salmon, [
            "", header, header + "A\t0\n", "Name\tTPM\tTPM\nA\t1\t1\n", "Name\tcount\nA\t1\n",
            good + "A\t0\n", good + "\t1\n", good + "bad id\t2\n", good + "B\t1\tx\n", good + "B\n",
            *(good + f"B\t{v}\n" for v in ("", "-1", "NaN", "inf", "bad"))])

    def test_entire_parent_paf_validated_even_with_no_selection(self):
        self.selected.write_text("")
        edge = hit("x", "outside")
        self.check_invalid(self.paf, [
            "broken", edge.replace("x\t", "unknown\t"), edge.replace("x\t200", "x\t199"),
            edge.replace("+", "?"), edge + hit("x", "outside", 200, 201)])

    def test_cli_rejects_missing_conflicting_or_corrupt_inputs_before_writing(self):
        self.output.write_text("prior report")
        source = "--eligible", self.eligible
        missing = self.full.with_suffix(".missing")
        for args in ((), (*source, "--salmon", self.salmon), ("--eligible", missing)):
            result = self.cli(*args)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertEqual(self.output.read_text(), "prior report")
        self.paf.write_text(self.paf.read_text() + "broken\n")
        result = self.cli(*source)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("PAF", result.stderr)
        self.assertEqual(self.output.read_text(), "prior report")

    def test_output_aliases(self):
        for path in (*self.inputs, self.eligible, self.salmon):
            source = ("--salmon", path) if path == self.salmon else ("--eligible", self.eligible)
            alias = path.with_suffix(".link")
            alias.hardlink_to(path)
            symlink = path.with_suffix(".symlink")
            symlink.symlink_to(path)
            before = path.read_bytes()
            for output in (path, alias, symlink):
                with self.subTest(output=output):
                    result = self.cli(*source, output=output)
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertIn("output must differ", result.stderr)
                    self.assertEqual(path.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
