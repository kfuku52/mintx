"""Synthetic MinTx coding subsets and native completeness marker rows."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import protein_redundancy as audit
else:
    import protein_redundancy as audit


MAP = "transcript\trepresentative\tlength\torf_aa\n"
MARKERS = "marker_id\tfull_status\tfull_hit_ids\tfull_coverage\tfull_score\testimator\n"
GENE = "ATG" + "GCT" * 99 + "TGA"
PROTEIN = "M" + "A" * 99


class ProteinTest(unittest.TestCase):
    def test_complete_atg_only(self):
        for seq in (GENE[:-1], GENE[3:], "CTG" + GENE[3:], GENE[:6] + GENE[9:],
                    GENE.replace("GCT", "GCN", 1)):
            self.assertEqual(audit.longest_orf(seq, 1), "")
        for offset in range(3):
            self.assertEqual(audit.longest_orf("C" * offset + GENE, 1), PROTEIN)
            reverse = "TCA" + "AGC" * 99 + "CAT"
            self.assertEqual(audit.longest_orf("G" * offset + reverse, 1), PROTEIN)

    def test_longest_and_ties(self):
        lys = "ATG" + "AAA" * 99 + "TAA"
        reverse = "TTA" + "TTT" * 99 + "CAT"
        # First ORF starts in frame 1, second in frame 0.
        self.assertEqual(audit.longest_orf("C" + GENE + "NN" + lys, 1), PROTEIN)
        self.assertEqual(audit.longest_orf(reverse + "N" + GENE, 1), PROTEIN)
        self.assertEqual(audit.longest_orf(GENE + "NATG" + lys, 1), "MM" + "K" * 99)
        self.assertEqual(audit.longest_orf(GENE + "N" + reverse + "CAT", 1), "MM" + "K" * 99)

    def test_ciliate_code(self):
        for seq in ("ATGTAATAG" + "GCT" * 97 + "TGA", "TCA" + "AGC" * 97 + "CTATTACAT"):
            self.assertEqual(audit.longest_orf(seq, 1), "")
            self.assertEqual(audit.longest_orf(seq, 6), "MQQ" + "A" * 97)
        for stop in ("TAA", "TAG"):
            seq = GENE[:-3] + stop
            self.assertEqual(audit.longest_orf(seq, 1), PROTEIN)
            self.assertEqual(audit.longest_orf(seq, 6), "")

    def test_priority_and_lcs_boundary(self):
        self.assertEqual(audit.classify("", ""), "missing_orf")
        self.assertEqual(audit.classify(PROTEIN, PROTEIN), "exact")
        self.assertEqual(audit.classify("M" + PROTEIN + "Q" * 10, PROTEIN), "contained")
        # A noncontiguous subsequence. The longer length determines the cutoff.
        for gap, expected in ((5, "near"), (6, "other")):
            longer = PROTEIN[:50] + "K" * gap + PROTEIN[50:]
            self.assertEqual(audit.lcs_length(PROTEIN, longer), 100)
            self.assertEqual(audit.classify(longer, PROTEIN), expected)
            self.assertEqual(audit.classify(PROTEIN, "M" + "K" * gap + "A" * (99 - gap)), expected)


class AuditTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.fasta = root / "coding.fa"
        self.mapping = root / "map.tsv"
        self.markers = root / "coding.markers"
        self.output = root / "audit.json"
        # a and b encode the same protein. Their representative is outside the subset.
        self.fasta.write_text(f">a description\nATG\n{GENE[3:]}\n>b\naug{'gcc' * 99}uga\n"
                              f">c\nATGGCT{GENE[3:]}\n>d\nATG{'AAA' * 5}{'GCT' * 94}TGA\n"
                              f">e\nATG{'AAA' * 99}TGA\n>z\n{GENE[:-3]}\n")
        self.mapping.write_text(MAP + "r\tr\t50\t0\na\tr\t303\t100\nb\tr\t303\t100\n"
                                "c\tc\t306\t101\nd\td\t303\t100\ne\te\t303\t100\nz\tz\t300\t0\n")
        self.markers.write_text(MARKERS + "1at2759\tD\ta;b;c\t1.0\t80\tnative\n"
                                "2at2759\tD\td;b;e;a\t0.99\t70\tnative\n"
                                "3at2759\tD\td;z\t0.95\t60\tnative\n"
                                "4at2759\tS\tc\t1.0\t90\tnative\n5at2759\tM\t\t0\t0\tnative\n")

    def cli(self, output, code=1):
        return subprocess.run([sys.executable, "-BS", audit.__file__, "--fasta", self.fasta,
                               "--map", self.mapping, "--markers", self.markers,
                               "--genetic-code", str(code), "--output", output],
                              capture_output=True, text=True)

    def test_cli_all_pairs_per_marker(self):
        result = self.cli(self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(self.output.read_text())
        self.assertEqual(report["duplicated_markers"], 3)
        self.assertEqual(report["total_pairs"], 10)
        self.assertEqual(report["same_group_pairs"], 2)
        self.assertEqual(report["pair_counts"], dict(exact=2, contained=2, near=2,
                                                     other=3, missing_orf=1))
        self.assertEqual(report["marker_counts"], dict(all_similar=1, has_other=1, missing_orf=1))
        markers = report["markers"]
        self.assertEqual(markers["1at2759"]["category"], "all_similar")
        self.assertEqual(markers["2at2759"]["category"], "has_other")
        self.assertEqual(markers["3at2759"]["category"], "missing_orf")
        pairs = markers["2at2759"]["pairs"]
        self.assertEqual([(p["hit_ids"], p["classification"], p["same_group"]) for p in pairs],
                         [(["a", "b"], "exact", True), (["a", "d"], "near", False),
                          (["a", "e"], "other", False), (["b", "d"], "near", False),
                          (["b", "e"], "other", False), (["d", "e"], "other", False)])

    def test_cli_code_must_match_map(self):
        tail = "GCT" * 97 + "TGA"
        self.fasta.write_text(f">a\nATGTAATAG{tail}\n>b\nATGCAACAG{tail}\n")
        self.markers.write_text(MARKERS + "m\tD\ta;b\t1\t80\tnative\n")
        result = self.cli(self.output, 1)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("orf_aa", result.stderr)
        self.assertFalse(self.output.exists())
        result = self.cli(self.output, 6)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(self.output.read_text())["pair_counts"]["exact"], 1)

    def test_no_duplicated_markers(self):
        self.markers.write_text(MARKERS + "m\tS\ta\t1\t80\tnative\n")
        report = audit.audit(self.fasta, self.mapping, self.markers, 6)
        self.assertEqual(report["total_pairs"], 0)
        self.assertEqual(report["markers"], {})

    def test_invalid_inputs(self):
        row = "m\tD\ta;b\t1\t80\tnative\n"
        cases = [(self.markers, MARKERS + row.replace("a;b", ids))
                 for ids in ("a", "a;a", "a;;b", "a;b;", "a;r", "a;unknown")]
        cases += [(self.markers, value) for value in
                  (row, MARKERS + row * 2, MARKERS + "m\tD\ta;b")]
        cases += [(self.mapping, self.mapping.read_text().replace("a\tr\t303\t100", value))
                  for value in ("a\tr\t304\t100", "a\tr\t303\t0", "a\tx\t303\t100",
                                "a\tr\t303\t-1", "x\tr\t303\t100", "b\tr\t303\t100")]
        cases += [(self.fasta, self.fasta.read_text() + extra)
                  for extra in (">a\n" + GENE, ">\nA", ">x\nA", ">r\n", ">r\n!")]
        for path, value in cases:
            with self.subTest(path=path.name, value=value):
                original = path.read_text()
                path.write_text(value)
                with self.assertRaises(ValueError):
                    audit.audit(self.fasta, self.mapping, self.markers, 1)
                path.write_text(original)

    def test_no_input_overwrite(self):
        self.output.hardlink_to(self.markers)
        for path in (self.fasta, self.mapping, self.markers, self.output):
            before = path.read_bytes()
            result = self.cli(path)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("output must differ", result.stderr)
            self.assertEqual(path.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
