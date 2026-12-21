import tempfile
import unittest
from pathlib import Path

from bench.prokaryotic_recovery import score


def hit(q, size, qs, n, start, chrom="c", strand="+", cg=None, span=None, mq=60):
    return (f"{q}\t{size}\t{qs}\t{qs+n}\t{strand}\t{chrom}\t1000\t{start}\t"
            f"{start+(span or n)}\t{n}\t{n}\t{mq}\tcg:Z:{cg or str(n)+'='}\n")


class RecoveryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.bed = self.root / "cds.bed"
        self.bed.write_text("c\t0\t200\ta\nc\t200\t400\tb\nc\t450\t500\tshort\n")
        self.depth = self.root / "depth"
        self.depth.write_text("".join(f"c\t{i}\t2\t1\n" for i in range(1, 1001)))

    def run_case(self, rows, circular=()):
        paf = self.root / "a.paf"
        paf.write_text(rows)
        lengths = dict(line.split("\t")[:2] for line in rows.splitlines())
        assembly = self.root / "a.fa"
        assembly.write_text("".join(f">{q}\n{'A'*int(n)}\n" for q, n in lengths.items()))
        return score(assembly, self.bed, self.depth, paf, circular)

    def test_operon_and_duplicate(self):
        x = self.run_case(hit("q", 400, 0, 400, 0) + hit("r", 200, 0, 200, 0))
        self.assertEqual(x["recovered_ids"], ["a", "b"])
        self.assertEqual((x["eligible"], x["recovery"], x["chimera_candidates"]), (2, 1, 0))

    def test_fragments_and_ambiguous_coverage(self):
        self.depth.write_text("".join(f"c\t{i}\t1\t{int(i<=160)}\n" for i in range(1, 401)))
        x = self.run_case(hit("a", 100, 0, 100, 0) + hit("b", 100, 0, 100, 100))
        self.assertEqual((x["eligible"], x["recovery"], x["excluded_ambiguous"]), (1, 0, 1))
        self.depth.write_text("")
        self.assertIsNone(self.run_case(hit("a", 200, 0, 200, 0))["recovery"])

    def test_local_identity_and_deletions(self):
        x = self.run_case(hit("a", 400, 0, 400, 0, cg="190=10X11X189="))
        self.assertEqual(x["recovered_ids"], ["a"])
        self.assertEqual(self.run_case(hit("a", 180, 0, 180, 0))["recovered"], 1)
        self.assertEqual(self.run_case(hit("a", 179, 0, 179, 0))["recovered"], 0)
        x = self.run_case(hit("x", 180, 0, 180, 0, cg="90=20D90=", span=200))
        self.assertEqual(x["recovered"], 0)
        self.assertEqual(self.run_case(hit("x", 211, 0, 211, 0, cg="100=11I100=", span=200))["recovered"], 0)
        with self.assertRaisesRegex(ValueError, "eqx"):
            self.run_case(hit("a", 200, 0, 200, 0, cg="200M"))

    def test_circular_origin_requires_adjacent_alignments_in_both_orientations(self):
        self.bed.write_text("c\t900\t1000\twrap\nc\t0\t100\twrap\n")
        for strand, a, b in [("+", 0, 200), ("-", 200, 0)]:
            rows = hit("q", 400, a, 200, 800, strand=strand) + hit("q", 400, b, 200, 0, strand=strand)
            x = self.run_case(rows, ["c"])
            self.assertEqual((x["recovered"], x["chimera_candidates"]), (1, 0))
            with self.assertRaisesRegex(ValueError, "multi-part"):
                self.run_case(rows)
        gap = hit("q", 410, 0, 200, 800) + hit("q", 410, 210, 200, 0)
        self.assertEqual(self.run_case(gap, ["c"])["recovered"], 0)

    def test_circular_cds_is_still_eligible_without_a_hit_on_its_replicon(self):
        self.bed.write_text("c\t900\t1000\twrap\nc\t0\t100\twrap\np\t0\t200\tx\n")
        for rows in ["", hit("r", 200, 0, 200, 0, chrom="p")]:
            x = self.run_case(rows, ["c"])
            self.assertEqual((x["eligible"], x["recovered"], x["recovery"]), (1, 0, 0))
        self.bed.write_text("c\t900\t999\twrap\nc\t0\t100\twrap\n")
        with self.assertRaisesRegex(ValueError, "multi-part"):
            self.run_case(hit("r", 200, 0, 200, 0), ["c"])

    def test_chimeras_require_two_distinct_reliable_pieces(self):
        rows = ""
        for name in ("op", "inv", "join", "repeat", "overlap"):
            rows += hit(name, 400, 0, 200, 0)
        rows += hit("op", 400, 200, 200, 200) + hit("inv", 400, 200, 200, 200, strand="-")
        rows += hit("join", 400, 200, 200, 0, chrom="p") + hit("repeat", 400, 200, 200, 0, chrom="p", mq=0)
        rows += hit("overlap", 400, 100, 200, 200, chrom="p")
        x = self.run_case(rows)
        self.assertEqual(x["chimera_ids"], ["inv", "join"])
        self.assertEqual(x["chimera_rate"], 0.4)
