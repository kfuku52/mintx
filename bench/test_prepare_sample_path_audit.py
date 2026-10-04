import tempfile
import unittest
from pathlib import Path

from bench.prepare_sample_path_audit import prepare


class SamplePathAuditTests(unittest.TestCase):
    def test_only_passing_reciprocal_hit_is_used_and_length_is_checked(self):
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            attribution, paf, fasta = root / "a.tsv", root / "a.paf", root / "a.fa"
            attribution.write_text("transcript\nref\n")
            # A perfect target-only hit is not a reciprocal recovery.
            paf.write_text("long\t1000\t0\t100\t+\tref\t100\t0\t100\t100\t100\t60\n"
                           "sample\t100\t0\t100\t-\tref\t100\t0\t100\t96\t100\t60\n")
            fasta.write_text(">long\n" + "A" * 1000 + "\n>sample\n" + "C" * 100 + "\n")
            rows, hypotheses = prepare(attribution, paf, fasta)
            self.assertEqual(hypotheses, {"ref": "C" * 100})
            self.assertEqual(rows[0]["comparator_query"], "sample")
            self.assertEqual(rows[0]["sequence_scope"], "comparator_hypothesis_not_truth")
            fasta.write_text(">sample\nACGT\n")
            with self.assertRaisesRegex(ValueError, "length mismatch"):
                prepare(attribution, paf, fasta)

    def test_missing_passing_hit_is_an_error(self):
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            attribution, paf, fasta = root / "a.tsv", root / "a.paf", root / "a.fa"
            attribution.write_text("transcript\nref\n")
            paf.write_text("sample\t100\t0\t100\t+\tref\t100\t0\t100\t94\t100\t60\n")
            fasta.write_text(">sample\n" + "C" * 100 + "\n")
            with self.assertRaisesRegex(ValueError, "no passing"):
                prepare(attribution, paf, fasta)


if __name__ == "__main__":
    unittest.main()
