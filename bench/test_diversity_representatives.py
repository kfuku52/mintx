"""Checks for reranking fixed groups without rewriting any transcript."""

import csv
import gzip
import random
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from .diversity_panel import Locus
    from .diversity_phase_selection import Scorer, score, validate
    from .diversity_representatives import choose, comparable, read_fasta, reverse, run
else:
    from diversity_panel import Locus
    from diversity_phase_selection import Scorer, score, validate
    from diversity_representatives import choose, comparable, read_fasta, reverse, run


SEQ = "".join(random.Random(7).choices("ACGT", k=400))


def change(seq, *offsets):
    result = list(seq)
    for i in offsets:
        result[i] = "C" if result[i] == "A" else "A"
    return "".join(result)


class Selection(unittest.TestCase):
    def setUp(self):
        self.primary = {"x": SEQ, "y": change(SEQ, 50), "z": change(SEQ, 100)}
        self.phased = dict(self.primary, x=change(SEQ, 60))
        self.catalog = {name: ("x", len(seq), 0) for name, seq in self.primary.items()}

    def test_edited_or_incomplete_peer_keeps_original(self):
        self.phased["y"] = change(SEQ, 3)
        self.primary["z"] = self.phased["z"] = SEQ[10:]
        self.catalog["z"] = ("x", 390, 0)
        self.assertEqual(choose(self.primary, self.phased, self.catalog), {"x": "x"})

    def test_same_orf_and_no_cross_group_substitution(self):
        self.catalog["x"] = ("x", 400, 110)
        self.catalog["z"] = ("z", 400, 110)
        self.assertEqual(choose(self.primary, self.phased, self.catalog), {"x": "x", "z": "z"})
        self.catalog["y"] = ("x", 400, 110)
        self.assertEqual(choose(self.primary, self.phased, self.catalog), {"x": "y", "z": "z"})
        self.assertEqual(choose(self.primary, self.primary, self.catalog), {"x": "x", "z": "z"})

    def test_ties_follow_length_then_fasta_order(self):
        self.assertEqual(choose(self.primary, self.phased, self.catalog), {"x": "y"})
        for name, seq in [("y", SEQ[2:]), ("z", SEQ + "GG")]:
            self.primary[name] = self.phased[name] = seq
            self.catalog[name] = ("x", len(seq), 0)
        self.assertEqual(choose(self.primary, self.phased, self.catalog), {"x": "z"})

    def test_ungapped_thresholds_and_reverse(self):
        self.assertTrue(comparable(SEQ, reverse(SEQ[8:])))
        self.assertFalse(comparable(SEQ, SEQ[9:]))
        self.assertTrue(comparable(SEQ, change(SEQ, *range(8))))
        self.assertFalse(comparable(SEQ, change(SEQ, *range(9))))
        self.assertFalse(comparable(SEQ, SEQ[10:] + "TTTTTTTTTT"))
        self.assertFalse(comparable(SEQ, SEQ))

    def test_native_map_requires_the_same_partition_and_rank_class(self):
        before = dict(self.catalog, z=("z", 400, 0))
        after = dict(before, x=("y", 400, 0), y=("y", 400, 0))
        self.assertEqual(validate(self.primary, before, after), {"x": "y", "z": "z"})
        for invalid in [dict(after, x=before["x"]), dict(after, z=after["y"]),
                        dict(after, y=("y", 400, 105))]:
            with self.assertRaises(ValueError):
                validate(self.primary, before, invalid)
        with self.assertRaises(ValueError):
            validate(self.primary, dict(before, y=("x", 400, 105)), dict(after, y=("y", 400, 105)))

    def test_native_score_counts_sources_once_and_rejects_mosaics(self):
        other = change(SEQ, 80, 260)
        scorer = Scorer([Locus(0, 0, (SEQ, other), (0.5, 0.5), 15)], 100)
        records = {"a": SEQ, "b": reverse(other), "c": change(SEQ, 80)}
        placements = scorer.layout(records)
        self.assertEqual(score(scorer, records, placements),
                         dict(locus=1, exact_locus=1, switches=1, pairs=3))
        self.assertEqual(score(scorer, {"c": records["c"]}, placements)["locus"], 0)


class FileContract(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = Path(folder.name)
        self.assembly, self.alt, self.table, self.out = (
            root / name for name in ("full.fa", "alt.fa.gz", "map.tsv", "out"))
        self.assembly.write_text(f">a\n{SEQ}\n>b\n{change(SEQ, 5)}\n>c\n{SEQ}\n")
        with gzip.open(self.alt, "wt") as f:
            f.write(f">a.phased\n{change(SEQ, 6)}\n>b.phased\n{change(SEQ, 5)}\n>c.phased\n{SEQ}\n")
        self.table.write_text("transcript\trepresentative\tlength\torf_aa\n"
                              "a\ta\t400\t0\nb\ta\t400\t0\nc\tc\t400\t0\n")

    def test_primary_records_and_audit_only(self):
        run(self.assembly, self.alt, self.table, self.out)
        self.assertEqual(read_fasta(self.out / "selected.fa"), {"b": change(SEQ, 5), "c": SEQ})
        with (self.out / "choices.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([(r["representative"], r["selected"], r["representative_edits"])
                          for r in rows], [("a", "b", "1"), ("c", "c", "0")])
        with self.assertRaises(FileExistsError):
            run(self.assembly, self.alt, self.table, self.out)

    def test_wrong_map_or_phase_product_fails_before_output(self):
        original = self.table.read_text()
        for bad in (original.replace("400", "401"), original.replace("c\tc", "d\td"),
                    original.replace("a\ta", "a\tb")):
            self.table.write_text(bad)
            with self.assertRaises(ValueError):
                run(self.assembly, self.alt, self.table, self.out)
            self.assertFalse(self.out.exists())
        self.table.write_text(original)
        with self.assertRaises(ValueError):
            run(self.assembly, self.assembly, self.table, self.out)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
