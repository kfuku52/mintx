from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from bench.long_polish_pairs import compare


class PolishPairsTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        d = Path(tmp.name)
        self.old, self.new = [
            [d / (prefix + suffix) for suffix in (".fa", ".tsv", ".paf")]
            for prefix in ("old", "new")
        ]
        for fa, tsv, paf in (self.old, self.new):
            fa.write_text("".join(f">{q}\n{'A' * 110}\n" for q in "abcdef"))
            tsv.write_text("unchanged\n")
            paf.write_text("")

    @staticmethod
    def hit(
        q, target="t", matches=88, strand="+", span=100, target_end=98, cigar="98M2I"
    ):
        return (
            f"{q}\t110\t0\t{span}\t{strand}\t{target}\t120\t0\t{target_end}\t"
            f"{matches}\t100\t60\tcg:Z:{cigar}\n"
        )

    def test_matches_take_priority_and_switches_are_excluded(self):
        self.old[2].write_text("".join(self.hit(q) for q in "abcde"))
        self.new[2].write_text(
            self.hit("a", "other", 87)
            + self.hit("a", matches=96)
            + self.hit("b", matches=80)
            + self.hit("c", strand="-")
            + self.hit("d", "other")
            + self.hit("e", span=98, cigar="96M2I2D")
            + self.hit("f")
        )
        result = compare(self.old, self.new)
        self.assertEqual(result["paired"], 2)
        self.assertEqual(result["previous_pct"], 88)
        self.assertEqual(result["higher"], 1)
        self.assertEqual(result["lower"], 1)
        self.assertEqual(result["new_inserted"], 4)
        self.assertEqual(result["switched"], 2)
        self.assertEqual(result["gained"], 1)
        self.assertEqual(result["lost"], 1)

    def test_deletions_and_missing_cigar(self):
        self.old[2].write_text(self.hit("a", span=99, target_end=100, cigar="97M1D2M"))
        self.new[2].write_text(self.hit("a"))
        result = compare(self.old, self.new)
        self.assertEqual(result["previous_deleted"], 1)
        self.assertEqual(result["same"], 1)
        self.new[2].write_text(self.hit("a", cigar=""))
        with self.assertRaisesRegex(ValueError, "minimap2 -c"):
            compare(self.old, self.new)

    def test_no_pairs_and_changed_catalog(self):
        self.assertIsNone(compare(self.old, self.new)["new_pct"])
        self.new[0].write_text(">other\nAAAA\n")
        with self.assertRaisesRegex(ValueError, "catalog IDs"):
            compare(self.old, self.new)
        self.new[1].write_text("changed\n")
        with self.assertRaisesRegex(ValueError, "evidence"):
            compare(self.old, self.new)
