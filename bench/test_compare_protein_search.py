"""Toy transcript searches and synthetic Swiss-Prot records only."""

import gzip
import io
import json
import random
import tempfile
import unittest
from collections import Counter
from contextlib import redirect_stderr
from pathlib import Path

import compare_protein_search as cli


def hit(query="q1", subject="A", bits=80, evalue="1e-10", **changes):
    fields = dict(q=query, s=subject, identity=100, length=10, mismatch=0, gap=0,
                  qs=1, qe=30, ss=1, se=10, e=evalue, bits=bits, frame=1, title="Protein name")
    fields.update(changes)
    return "\t".join(map(str, fields.values())) + "\n"


def translate(dna, frame):
    # Decode independently of the generator's codon table.
    if frame < 0:
        dna = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    dna = dna[abs(frame) - 1:]
    code = ("KNKNTTTTRSRSIIMI" "QHQHPPPPRRRRLLLL"
            "EDEDAAAAGGGGVVVV" "*Y*YSSSS*CWCLFLF")
    return "".join(code[16 * "ACGT".index(a) + 4 * "ACGT".index(b) + "ACGT".index(c)]
                   for a, b, c in zip(*[iter(dna)] * 3, strict=True))


class ProteinSearchTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        base = Path(temp.name)
        self.query = base / "queries.fa"
        self.diamond = base / "diamond.tsv"
        self.native = base / "native.tsv"
        self.output = base / "report.json"
        self.db = base / "db.fasta.gz"
        self.truth = base / "truth.tsv"
        self.query.write_text("".join(f">q{i} description\n{'actgn' * 6}\n{'CAT' * 10}\n"
                                      for i in range(1, 9)))
        self.diamond.touch()
        self.native.touch()
        self.compare_args = ["compare", "--query", self.query, "--diamond", self.diamond,
                             "--native", self.native, "--output", self.output]
        self.controls_args = ["controls", "--swissprot", self.db, "--query", self.query,
                              "--truth", self.truth, "--count", "6", "--seed", "42"]

    def invoke(self, *args):
        cli.main(list(map(str, args)))

    def reject(self, *args):
        stderr = io.StringIO()
        with redirect_stderr(stderr), self.assertRaises(SystemExit) as error:
            self.invoke(*args)
        self.assertEqual(error.exception.code, 2)
        self.assertIn("error:", stderr.getvalue())

    def compare(self, *args):
        self.invoke(*self.compare_args, *args)
        return json.loads(self.output.read_text())

    def test_agreement_with_misses_ties_and_multiple_hsps(self):
        self.diamond.write_text(
            hit("q1", "B", 70) + hit("q1", "sp|A|ONE", 80, "1e-4", qs=31, qe=60)
            + hit("q1", "sp|A|ONE") + hit("q2", "C", 99)
            + hit("q3", "E", 83) + hit("q3", "D", 83)
            + hit("q4", "F", 90) + hit("q4", "H", 81)
            + hit("q5", "Z", 79) + hit("q6", "K", 80, "2e-10"))
        self.native.write_text(hit("q1", "B", 90) + hit("q1", "A", 90) + hit("q3", "E")
                               + hit("q4", "I") + hit("q6", "K") + hit("q7", "P"))
        report = self.compare()
        self.assertEqual(report["queries"], 8)
        for name, count, total in (
            ("diamond_hits", 6, 8), ("native_hits", 5, 8), ("both_hits", 4, 8),
            ("neither_hits", 1, 8), ("diamond_only", 2, 8), ("native_only", 1, 8),
            ("hit_recovery", 4, 6), ("reciprocal_overlap", 4, 5), ("top1_exact", 2, 6),
            ("strong_top1_exact", 1, 2), ("top1_set_overlap", 3, 6),
        ):
            self.assertEqual(report[name], dict(count=count, total=total, rate=count / total), name)
        self.assertEqual(report["top1_ties"]["diamond"]["count"], 1)
        self.assertEqual(report["top1_ties"]["native"]["count"], 1)
        overlap = report["top5_overlap"]
        self.assertEqual(overlap["queries"]["rate"], 3 / 6)
        self.assertEqual(overlap["diamond_accessions"]["rate"], 4 / 9)
        self.assertEqual(overlap["native_accessions"]["rate"], 4 / 6)
        self.assertNotIn("controls", report)

    def test_top_five_uses_distinct_accessions_and_breaks_boundary_tie(self):
        self.diamond.write_text("".join(hit("q1", acc, 100) for acc in "FEDCBA")
                                + hit("q1", "A", 99, qs=31, qe=60))
        self.native.write_text(hit("q1", "F"))
        report = self.compare()
        self.assertEqual(report["all_overlap"]["queries"]["count"], 1)
        self.assertEqual(report["top5_overlap"]["queries"]["count"], 0)
        self.native.write_text(hit("q1", "E"))
        self.assertEqual(self.compare()["top5_overlap"]["queries"]["count"], 1)

    def test_empty_searches(self):
        report = self.compare()
        self.assertIsNone(report["top1_exact"]["rate"])
        self.assertIsNone(report["reciprocal_overlap"]["rate"])
        self.assertEqual(report["neither_hits"]["rate"], 1)
        self.diamond.write_text(hit())
        self.assertEqual(self.compare()["strong_top1_exact"]["rate"], 0)

    def test_decimal_margin_includes_exactly_ten_bits(self):
        self.diamond.write_text(hit(bits="128.2") + hit(subject="B", bits="118.2"))
        self.native.write_text(hit())
        self.assertEqual(self.compare()["strong_top1_exact"]["rate"], 1)

    def test_reverse_gapped_and_sketch_coordinates(self):
        self.diamond.write_text(hit(frame=-2, qs=59, qe=30)
                                + hit("q2", frame="+3", qs=3, qe=29, gap=1, identity=90))
        sketch = hit(frame=-3, bits=10, evalue="1e-5")
        self.native.write_text(sketch)
        self.assertEqual(self.compare()["top1_exact"]["rate"], 0.5)
        self.diamond.write_text(sketch)
        self.reject(*self.compare_args)

    def test_invalid_hit_rows(self):
        bad = [hit().rstrip().rsplit("\t", 1)[0], hit().rstrip() + "\textra", hit() * 2,
               hit("unknown"), hit(subject="sp||TEST"), hit(subject="A B"), hit(title="  "),
               hit(identity="NaN"), hit(identity=101), hit(identity=-1), hit(length=0),
               hit(mismatch=-1), hit(mismatch=11), hit(gap=1), hit(length="10.0"),
               hit(qs=0), hit(qe=61), hit(qe=27), hit(qe=29), hit(ss=0), hit(ss=11),
               hit(se=11), hit(evalue="inf"), hit(evalue=-1), hit(bits="1e999"),
               hit(bits="9_0"), hit(bits=-2), hit(frame=0), hit(frame=4), hit(frame=2),
               hit(frame=-1), hit(qs=59, qe=30, frame=-1)]
        for row in bad:
            with self.subTest(row=row):
                self.native.write_text(row)
                self.reject(*self.compare_args)
                self.assertFalse(self.output.exists())

    def test_invalid_query_fasta(self):
        for data in ("", "ACGT", ">\nAC", ">a\n>b\nAT", ">a\nAT\n>a desc\nCT", ">a\nAX"):
            with self.subTest(data=data):
                self.query.write_text(data)
                self.reject(*self.compare_args)

    def test_labels_must_cover_queries_exactly(self):
        self.query.write_text(">q\nACGT\n")
        row = "q\texact\tABC\t1\n"
        for rows in ("", row * 2, "unknown\texact\tABC\t1", "q\texact\t-\t1",
                     "q\tshuffled\tABC\t1", "q\tother\t-\t1", "q\texact\tABC\t4"):
            with self.subTest(rows=rows):
                self.truth.write_text(cli.TRUTH_HEADER + "\n" + rows)
                self.reject(*self.compare_args, "--truth", self.truth)

    def write_database(self):
        rng = random.Random(9)

        def peptide(size):
            return "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=size))

        expected = {f"P{i}": peptide(n) for i, n in enumerate((100, 120, 200, 250, 320, 400))}
        duplicate = peptide(175)
        records = {"sp|D1|D_ARATH": duplicate, "sp|D2|D_MOUSE": duplicate,
                   "sp|F1|F_ARATH (Fragment)": peptide(110), "sp|X1|X_ARATH": peptide(120) + "X",
                   "sp|A1|A_ARATH": peptide(99), "sp|A2|B_ARATH": peptide(401),
                   "sp|Z1-2|Z_ARATH": peptide(111), "tr|T1|T_ARATH": peptide(200),
                   "sp|M1|M_MOUSE": peptide(140), "sp|R1|R_ARATH": "ACDE" * 40}
        records.update({f"sp|{a}|TEST{a}_ARATH Protein": seq for a, seq in expected.items()})
        with gzip.open(self.db, "wt") as stream:
            for header, seq in records.items():
                stream.write(f">{header}\n{seq[:45]}\n{seq[45:]}\n")
        return expected

    def test_controls_sampling_translation_and_reproducibility(self):
        expected = self.write_database()
        self.invoke(*self.controls_args)
        first = self.query.read_bytes(), self.truth.read_bytes()
        self.invoke(*self.controls_args)
        self.assertEqual(first, (self.query.read_bytes(), self.truth.read_bytes()))
        queries = dict(cli.fasta(self.query))
        rows = [line.split("\t") for line in self.truth.read_text().splitlines()[1:]]
        self.assertEqual(len(queries), 24)
        self.assertEqual(len(rows), 24)
        self.assertEqual({a for _, k, a, _ in rows if k == "exact"}, set(expected))
        self.assertEqual({int(f) for _, k, _, f in rows if k == "exact"}, {-3, -2, -1, 1, 2, 3})
        for query, category, acc, frame in rows:
            peptide = translate(queries[query], int(frame))
            if category == "exact":
                self.assertEqual(peptide, expected[acc])
            elif category == "diverged":
                distance = sum(a != b for a, b in zip(peptide, expected[acc], strict=True))
                self.assertEqual(distance, round(0.15 * len(peptide)))
            elif category == "shuffled":
                original = queries[query.replace("shuffled", "exact")]
                self.assertEqual(Counter(queries[query]), Counter(original))
                self.assertEqual(Counter(peptide), Counter(translate(original, int(frame))))
                self.assertNotEqual(peptide, translate(original, int(frame)))
            else:
                self.assertEqual(category, "low_complexity")
                self.assertEqual(len(set(peptide)), 1)
        self.invoke(*self.controls_args[:-1], "43")
        self.assertNotEqual(first[0], self.query.read_bytes())
        for count in (0, 8):
            self.reject(*self.controls_args[:-3], count)

    def test_control_metrics_by_engine_and_category(self):
        self.write_database()
        self.invoke(*self.controls_args[:-3], 1)
        acc = self.truth.read_text().splitlines()[1].split("\t")[2]
        self.diamond.write_text(hit("exact_000001", "WRONG") + hit("diverged_000001", acc)
                                + hit("low_complexity_000001"))
        self.native.write_text(hit("exact_000001", "WRONG", 120) + hit("exact_000001", acc)
                               + hit("shuffled_000001"))
        results = self.compare("--truth", self.truth)["controls"]
        for name, exact, diverged, shuffled, simple in (("diamond", 0, 1, 0, 1), ("native", 1, 0, 1, 0)):
            engine = results[name]
            self.assertEqual(engine["exact"]["top1"]["rate"], 0)
            self.assertEqual(engine["exact"]["any_rank"]["rate"], exact)
            self.assertEqual(engine["diverged"]["top1"]["rate"], diverged)
            self.assertEqual(engine["shuffled"]["any_hit_false_positive"]["rate"], shuffled)
            self.assertEqual(engine["low_complexity"]["any_hit_false_positive"]["rate"], simple)

    def test_path_collisions_do_not_overwrite_inputs(self):
        original = self.query.read_bytes()
        self.output.hardlink_to(self.query)
        self.reject(*self.compare_args)
        self.reject(*self.compare_args[:-1], self.native)
        self.write_database()
        self.reject(*self.controls_args[:4], self.db, *self.controls_args[5:])
        self.reject(*self.controls_args[:6], self.query, *self.controls_args[7:])
        self.assertEqual(self.query.read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
