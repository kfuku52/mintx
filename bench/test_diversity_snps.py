"""Marker format checks independent of genome alignment and FASTA parsing."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from .diversity_snps import markers
else:
    from diversity_snps import markers


FIRST = "Chr1\t101\t101\tA\tC\t1\t1\t1\tSNP1\tSYNAL7\tSNP\t-\n"
CONFLICT = "Chr1\t101\t101\tA\tG\t1\t1\t1\tSNP2\tSYNAL7\tSNP\t-"
LAST = "Chr1\t102\t102\tA\tC\t1\t2\t2\tSNP3\tSYNAL7\tSNP\t-\n"


class ParentalSNPs(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "markers.out"

    def reject(self, row, *, syri=True):
        first, last = (FIRST, LAST) if syri else ("1\t101\tA\tC\n", "1\t102\tA\tC\n")
        self.path.write_text(first + row + "\n" + last)
        with self.assertRaisesRegex(ValueError, r"markers\.out:2:"):
            markers(self.path, syri)

    def test_field_boundaries_and_padding(self):
        for syri, row in [(True, CONFLICT), (False, "Chr1\t101\tA\tG")]:
            fields = row.split("\t")
            for i, value in enumerate(fields):
                left, right = fields[:i], fields[i+1:]
                # SyRI permits omission of the entire final annotation.
                if i < 11:
                    with self.subTest(syri=syri, field=i+1, change="delete"):
                        self.reject("\t".join(left + right), syri=syri)
                if right:
                    with self.subTest(syri=syri, field=i+1, change="merge"):
                        self.reject("\t".join(left + [value + right[0]] + right[1:]), syri=syri)
                for replacement in ("", " ", " " + value, value + " "):
                    with self.subTest(syri=syri, field=i+1, replacement=replacement):
                        self.reject("\t".join(left + [replacement] + right), syri=syri)
            for i in range(len(fields)+1):
                for extra in ("", "extra"):
                    with self.subTest(syri=syri, before=i+1, extra=extra):
                        self.reject("\t".join(fields[:i] + [extra] + fields[i:]), syri=syri)

    def test_snp_fields_before_synteny_filter(self):
        for i, values in {
            0: ("-", "."), 3: ("W", "G", "AA"), 4: ("W", "A", "N", "-"),
            5: ("-", "."), 8: ("-", ".", "SNP", "SNP2x", "INS2", "SYNAL2"),
            9: ("-", ".", "SNP4", "SYNAL7SNP"),
            10: ("-", "SNP-", "SN", "snp", "INS", "SYNAL", "NOTAL"), 11: ("SNP", "extra")
        }.items():
            for value in values:
                fields = CONFLICT.split("\t")
                fields[i] = value
                with self.subTest(field=i+1, value=value):
                    self.reject("\t".join(fields))
        for index in (1, 6):
            for value in ("0", "-2", "+2", "1_0", "２", "1.0"):
                fields = CONFLICT.split("\t")
                fields[index:index+2] = [value, value]
                with self.subTest(field=index+1, value=value):
                    self.reject("\t".join(fields))
        for row in (CONFLICT.replace("\tG\t", "\tW\t"), CONFLICT.replace("SNP2", "DEL2"),
                    CONFLICT.replace("SNP\t-", "INS\t-"), CONFLICT.replace("101\t101", "101\t102")):
            with self.subTest(row=row):
                self.reject(row.replace("SYNAL7", "INVAL7"))

    def test_events_comments_and_position_conventions(self):
        self.path.write_text(
            "# SNP markers and genomic alignments\n\n"
            "Chr1\t1\t500\t-\t-\t1\t1\t500\tSYN1\t-\tSYN\t-\n"
            "Chr1\t1\t200\t-\t-\t1\t1\t200\tSYNAL7\tSYN1\tSYNAL\t-\n"
            "Chr1\t12\t12\tA\tAG\t1\t12\t13\tINS1\tSYNAL7\tINS\t-\n"
            "Chr1\t30\t31\tTG\tT\t1\t31\t31\tDEL1\tSYNAL7\tDEL\t-\n"
            "Chr1\t501\t600\t-\t-\t-\t-\t-\tNOTAL1\t-\tNOTAL\t-\n"
            + FIRST + CONFLICT.replace("SYNAL7", "INVAL7") + "\n"
            + "Chr1  102 102 a c 1 2 2 SNP3 SYNAL7 SNP\n")
        positions, alleles, counts = markers(self.path, syri=True)
        self.assertEqual(positions, {"1": [100, 101]})
        self.assertEqual(alleles, {"1": {100: "AC", 101: "AC"}})
        self.assertEqual((counts["snp_rows"], counts["nonsyntenic"], counts["duplicate_rows"]),
                         (3, 1, 0))

    def test_simple_header_and_ambiguous_allele(self):
        self.path.write_text("# note\nchromosome\tposition\ta\tb\nChr1\t6059\tt\tc\n")
        self.assertEqual(markers(self.path)[1], {"1": {6058: "TC"}})
        self.reject("1\t101\tW\tG", syri=False)
        self.reject("1\t101\tA\tW", syri=False)
        self.reject("chrom\tpos\tref\talt", syri=False)


if __name__ == "__main__":
    unittest.main()
