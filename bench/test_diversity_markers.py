"""Small independent examples with known genomic and query coordinates."""

import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from .diversity_io import reverse
    from .diversity_markers import evaluate
    from .diversity_paf import markers
else:
    from diversity_io import reverse
    from diversity_markers import evaluate
    from diversity_paf import markers


def paf(name="tx1", cs=":100", *, strand="+", matches=100, block=100,
        length=100, start=0, end=100, right=200, mapq=30, tp="P"):
    return (f"{name}\t{length}\t{start}\t{end}\t{strand}\t1\t10000\t100\t{right}"
            f"\t{matches}\t{block}\t{mapq}\ttp:A:{tp}\tcs:Z:{cs}\n")


class Markers(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = Path(folder.name)
        self.paf = root / "aligned.paf"
        self.tsv = root / "snps.tsv"
        self.syri = root / "snps.out.gz"
        self.fa, self.alt = root / "a.fa", root / "b.fa"
        self.tsv.write_text("1\t101\tA\tC\n1\t102\tA\tC\n")
        self.paf.write_text(paf())
        self.fa.write_text(">tx1\n" + "A"*100 + "\n")
        self.alt.write_text(">tx1.phased len=100\nC" + "A"*99 + "\n")

    def paired(self):
        return evaluate(self.paf, self.tsv, assembly=self.fa, changed=self.alt)

    def test_syri_damaged_event_cannot_hide_a_conflict(self):
        first = "Chr1\t101\t101\tA\tC\t1\t1\t1\tSNP1\tSYNAL7\tSNP\t-\n"
        last = "Chr1\t102\t102\tA\tC\t1\t2\t2\tSNP3\tSYNAL7\tSNP\t-\n"
        for row in (
            "Chr1\t101\t101\tA\tG\t1\t1\t1\tSNP2\tSYNAL7SNP\t-",
            "Chr1\t101\t101\tA\tG\t1\t1\t1\tSNP2\tSYNAL7\t\t-",
        ):
            with gzip.open(self.syri, "wt") as stream:
                stream.write(first + row + "\n" + last)
            with self.subTest(row=row, mode="standalone"), self.assertRaisesRegex(ValueError, ":2:"):
                evaluate(self.paf, self.syri, syri=True)
            with self.subTest(row=row, mode="paired"), self.assertRaisesRegex(ValueError, ":2:"):
                evaluate(self.paf, self.syri, syri=True, assembly=self.fa, changed=self.alt)

    def test_syri_gzip_synteny_alias_and_collision(self):
        def row(pos, alt="C", block="SYNAL7"):
            return f"Chr1\t{pos}\t{pos}\tA\t{alt}\t1\t1\t1\tSNP1\t{block}\tSNP\t-\n"
        with gzip.open(self.syri, "wt") as stream:
            stream.write(row(101) + row(102) * 2 + row(103) + row(103, "T")
                         + row(104, block="INV1")
                         + "Chr1\t105\t105\tA\tAC\t1\t5\t6\tINS1\tSYNAL7\tINS\t-\n")
        report = evaluate(self.paf, self.syri, syri=True)
        m = report["markers"]
        self.assertEqual((m["snp_rows"], m["nonsyntenic"], m["unique_sites"]), (6, 1, 1))
        self.assertEqual((m["duplicate_positions"], m["conflicting_positions"]), (2, 1))
        self.assertEqual(report["original"]["ref"], 1)
        self.assertEqual(report["covered_sites"], 1)

    def test_empty_syri_allele_preserves_column_numbers(self):
        row = "Chr1\t101\t101\tA\tC\t1\t1\t1\tSNP1\tSYNAL7\tSNP\t-\n"
        for allele in ("A", "C"):
            with gzip.open(self.syri, "wt") as stream:
                stream.write(row + row.replace(f"\t{allele}\t", "\t\t"))
            with self.subTest(allele=allele), self.assertRaisesRegex(ValueError, ":2: invalid parental SNP"):
                evaluate(self.paf, self.syri, syri=True)

    def test_malformed_syri_among_valid_sites(self):
        first = "Chr1\t101\t101\tA\tC\t1\t1\t1\tSNP1\tSYNAL7\tSNP\t-\n"
        last = "Chr1  102 102 A C 1 2 2 SNP3 SYNAL7 SNP\n"
        for bad in (
            "Chr1 101 101 A  1 1 1 SNP2 SYNAL7 SNP -",
            "Chr1\t101\t101\tA\tG\t1\t1\tSNP2\tSYNAL7\tSNP\t-",
            "Chr1 101 101 A G 1 1 1 extra SNP2 SYNAL7 SNP -",
            "Chr1\t101\t101\tA\tG\t1\t\t1\tSNP2\tSYNAL7\tSNP\t-",
            "Chr1 101 101 A G 1 0 0 SNP2 SYNAL7 SNP -",
            "Chr1 101 101 A G 1 1 2 SNP2 INV1 SNP -",
        ):
            with gzip.open(self.syri, "wt") as stream:
                stream.write(first + bad + "\n" + last)
            with self.subTest(row=bad, mode="reader"), self.assertRaisesRegex(ValueError, ":2:"):
                markers(self.syri, True)
            with self.subTest(row=bad, mode="standalone"), self.assertRaisesRegex(ValueError, ":2:"):
                evaluate(self.paf, self.syri, syri=True)
            with self.subTest(row=bad, mode="paired"), self.assertRaisesRegex(ValueError, ":2:"):
                evaluate(self.paf, self.syri, syri=True, assembly=self.fa, changed=self.alt)

    def test_syri_conflict_removes_pair(self):
        first = "Chr1\t101\t101\tA\tC\t1\t1\t1\tSNP1\tSYNAL7\tSNP\t-\n"
        last = "Chr1  102 102 A C 1 2 2 SNP3 SYNAL7 SNP\n"
        conflict = "1\t101\t101\tA\tG\t1\t1\t1\tSNP2\tSYNAL7\tSNP\t-\n"
        self.paf.write_text(paf(cs=":1*ac:98", matches=99))
        self.fa.write_text(">tx1\nAC" + "A"*98)
        self.alt.write_text(">tx1.phased\n" + "A"*100)
        for extra, pairs in [("", 1), (conflict, 0)]:
            with gzip.open(self.syri, "wt") as stream:
                stream.write(first + extra + last)
            r = evaluate(self.paf, self.syri, syri=True, assembly=self.fa, changed=self.alt)
            m, old, p = r["markers"], r["original"], r["paired"]
            self.assertEqual((m["unique_sites"], m["conflicting_positions"]), (1+pairs, 1-pairs))
            self.assertEqual((old["pairs"], old["inconsistent_pairs"]), (pairs, pairs))
            self.assertEqual((p["pairs_compared"], p["made_concordant"]), (pairs, pairs))

    def test_tsv_header_duplicate(self):
        self.tsv.write_text("chrom\tpos\tref\talt\n1\t3\tT\tC\nChr1\t3\tT\tC\n1\t6059\tT\tC\n")
        pos, alleles, stats = markers(self.tsv)
        self.assertEqual(pos, {"1": [6058]})
        self.assertEqual(alleles["1"][6058], "TC")
        self.assertEqual(stats["duplicate_rows"], 1)

    def test_bad_snps_are_errors(self):
        for row in ("1 2 A C", "1\t-1\tA\tC", "1\t0\tA\tC", "1\t2\tAC\tC", "1\t3\tA\tA",
                    "1\t3\tA\tN", "1\tpos\tA\tG", "1\t2\tA\tC\textra", "1\t3\tA\t"):
            self.tsv.write_text("1\t6\tG\tT\n" + row + "\n")
            with self.subTest(row=row), self.assertRaisesRegex(ValueError, ":2:"):
                markers(self.tsv)
        for row in ("bad", "1 x x T A 1 1 1 SNP1 SYN1 SNP", "1 1 2 T A 1 1 1 SNP1 SYN1 SNP"):
            self.tsv.write_text(row)
            with self.subTest(row=row), self.assertRaises(ValueError):
                markers(self.tsv, True)

    def test_minus_splice_substitutions_and_query_clipping(self):
        self.paf.write_text(paf(cs=":20*ac:29~gt100ag*ac:49", strand="-",
                                matches=98, length=104, start=1, end=101, right=300))
        self.tsv.write_text("".join(f"Chr1\t{i}\tA\tC\n" for i in [101, 111, 121, 151, 250, 251]))
        before = "GGG" + "A"*20 + "C" + "A"*29 + "C" + "A"*49 + "G"
        after = before.replace("C", "A")
        self.fa.write_text(">tx1\n" + reverse(before))
        self.alt.write_text(">tx1.phased\n" + reverse(after))
        r = self.paired()
        old, new, p = r["original"], r["changed"], r["paired"]
        self.assertEqual((r["covered_sites"], old["ref"], old["alt"]), (4, 2, 2))
        self.assertEqual((old["pairs"], old["inconsistent_pairs"], old["mixed_two_each"]), (3, 1, 1))
        self.assertEqual((old["supported_pairs"], old["supported_inconsistent_pairs"]), (1, 1))
        self.assertEqual((old["supported_records"], old["supported_mixed_fraction"]), (1, 1))
        self.assertEqual((p["pairs_compared"], p["made_concordant"], new["mixed"]), (3, 1, 0))
        self.assertEqual((p["original_inconsistency"], p["changed_inconsistency"]), (1/3, 0))
        self.assertEqual((p["gained_unique_parental_alleles"], p["lost_unique_parental_alleles"]),
                         (2, 2))

    def test_indels_and_third_allele(self):
        # Two gaps in a 201-column alignment, one third allele, one ALT.
        self.paf.write_text(paf(cs=":10+g:5-a:10*at:70*ac:102", matches=197,
                                block=201, length=200, end=200, right=300))
        self.tsv.write_text("".join(f"1\t{i}\tA\tC\n" for i in [101, 116, 127, 198]))
        old = "A"*10 + "G" + "A"*15 + "T" + "A"*70 + "C" + "A"*102
        self.fa.write_text(">tx1\n" + old)
        self.alt.write_text(">tx1\n" + old.replace("T", "A").replace("C", "N"))
        r = self.paired()
        c, p = r["original"], r["paired"]
        self.assertEqual((c["projected"], c["third_alleles"], c["inconsistent_pairs"]), (3, 1, 1))
        self.assertEqual((p["gained_calls"], p["lost_calls"], p["pairs_compared"]), (1, 1, 0))
        self.assertEqual((p["no_call_pairs"], p["gained_pairs"], r["changed"]["unknown"]), (2, 1, 1))

    def test_original_and_suffixed_names(self):
        for name in ["tx1", "tx1.phased"]:
            self.alt.write_text(f">{name}\nC" + "A"*99)
            p = self.paired()["paired"]
            self.assertEqual((p["made_concordant"], p["made_discordant"]), (0, 1))
        self.assertEqual(self.paired()["changed"]["mixed_fraction"], 1)

    def test_no_information_and_zero_denominators(self):
        self.tsv.write_text("1\t6059\tT\tC\n")
        r = self.paired()
        self.assertEqual(r["original"]["zero_calls"], 1)
        self.assertIsNone(r["original"]["inconsistency"])
        self.assertEqual(r["paired"]["pairs_compared"], 0)
        self.assertEqual(r["paired"]["zero_comparable_pairs_records"], 1)
        self.assertEqual(r["paired"]["zero_projected_records"], 1)
        self.assertEqual(r["paired"]["records_compared"], 0)
        self.assertIsNone(r["paired"]["original_inconsistency"])

    def test_mismatch_duplicate_and_length_refusal(self):
        for header in ["tx1.phased.phased", "tx2", "tx1\n" + "A"*100 + "\n>tx1.phased",
                       "tx1\nA\n>tx1"]:
            self.alt.write_text(">" + header + "\n" + "A"*100)
            with self.assertRaises(ValueError):
                self.paired()
        self.alt.write_text(">tx1\nA")
        with self.assertRaises(ValueError):
            self.paired()
        with self.assertRaises(ValueError):
            evaluate(self.paf, self.tsv, assembly=self.fa)

    def test_mapq_identity_coverage_secondary_and_split(self):
        self.paf.write_text(paf("low", mapq=29) + paf("noqual", mapq=255) +
                            paf("short", length=106) + paf("poor", matches=97) +
                            paf("multi") * 2 + paf("ok", tp="S") +
                            paf("ok", cs=":95", length=100, end=95, right=195,
                                matches=95, block=95))
        r = evaluate(self.paf, self.tsv)
        self.assertEqual((r["filters"]["localized"], r["filters"]["filtered"]), (1, 4))
        self.assertEqual((r["filters"]["split_queries"], r["original"]["pairs"]), (1, 1))

    def test_explicit_no_hit_checks_query_before_filtering(self):
        self.fa.write_text(self.fa.read_text() + ">tx2\n" + "A"*100)
        self.alt.write_text(self.alt.read_text() + ">tx2.phased\n" + "A"*100)
        no_hit = "\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n"
        for query in ("tx2\t99", "unrelated\t100", "tx2\tbad"):
            self.paf.write_text(paf() + query + no_hit)
            with self.subTest(query=query), self.assertRaisesRegex(ValueError, ":2:"):
                self.paired()
        self.paf.write_text(paf() + "tx2\t100" + no_hit)
        r = self.paired()
        f = r["filters"]
        self.assertEqual((f["fasta_records"], f["mapped_rows"], f["without_primary"]), (2, 1, 1))
        self.assertEqual((f["localized"], r["original"]["pairs"], r["paired"]["pairs_compared"]),
                         (1, 1, 1))
        self.assertEqual(evaluate(self.paf, self.tsv)["original"]["records"], 1)
        self.paf.write_text("tx1\t100" + no_hit + "tx2\t100" + no_hit)
        r = self.paired()
        self.assertEqual((r["filters"]["without_primary"], r["paired"]["pairs_compared"]), (2, 0))
        self.assertIsNone(r["paired"]["original_inconsistency"])

    def test_malformed_projection_and_reference(self):
        for row in [paf(cs=":99"), paf(cs=":100?"), paf(cs="=A"), paf(cs="*gc:99"),
                    paf(cs="*ac:99"), paf("missing"), paf(length=101),
                    paf().replace("\t1\t10000", "\t2\t10000")]:
            self.paf.write_text(row)
            with self.subTest(row=row), self.assertRaises(ValueError):
                self.paired()

    def test_global_allele_union(self):
        self.fa.write_text(self.fa.read_text() + ">tx2\nC" + "A"*99)
        self.alt.write_text(self.alt.read_text() + ">tx2\n" + "A"*100)
        self.paf.write_text(paf() + paf("tx2", cs="*ac:99", matches=99))
        r = self.paired()
        self.assertEqual(r["original"]["sites_both_parents"], 1)
        self.assertEqual(r["paired"]["parent_changes"], 2)
        self.assertEqual(r["paired"]["lost_unique_parental_alleles"], 0)
        self.assertEqual(r["paired"]["gained_unique_parental_alleles"], 0)

    def test_standalone_json_cli(self):
        result = subprocess.run([sys.executable, "-BS", Path(__file__).with_name("diversity_markers.py"),
                                 "--markers", self.tsv, "--paf", self.paf, "--assembly", self.fa,
                                 "--changed", self.alt], check=True, capture_output=True)
        self.assertEqual(json.loads(result.stdout)["paired"]["made_discordant"], 1)


if __name__ == "__main__":
    unittest.main()
