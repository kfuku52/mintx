import importlib.util
import tempfile
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).with_name("evaluate_v2_kmer_ceiling.py")
SPEC = importlib.util.spec_from_file_location("evaluate_v2_kmer_ceiling", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class EvaluateV2KmerCeilingTests(unittest.TestCase):
    def test_streaming_recall_and_reverse_complement_canonicalization(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reference = root / "truth.fa"
            assembly = root / "assembly.fa"
            reference.write_text(">t1\nAACCGGTT\n>t2\nAAAATTTT\n")
            assembly.write_text(">a1\nAACCGGTT\n")
            metrics = MODULE.evaluate(reference, assembly, 5, {"t1"})
            self.assertEqual(metrics["reference_transcripts"], 2)
            self.assertEqual(metrics["reference_100_recovered"], 1)
            self.assertEqual(metrics["expressed_transcripts"], 1)
            self.assertEqual(metrics["expressed_100_recall"], 1.0)

    def test_ambiguous_bases_reset_the_rolling_kmer(self) -> None:
        observed = list(MODULE.canonical_kmers("AACNNGGTT", 3))
        expected = list(MODULE.canonical_kmers("AAC", 3)) + list(
            MODULE.canonical_kmers("GGTT", 3)
        )
        self.assertEqual(observed, expected)

    def test_gfa_segments_are_treated_as_assembly_sequences(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reference = root / "truth.fa"
            graph = root / "graph.gfa"
            reference.write_text(">t1\nAACCGGTT\n")
            graph.write_text("H\tVN:Z:1.0\nS\t0\tAACCGGTT\nL\t0\t+\t0\t+\t0M\n")
            metrics = MODULE.evaluate(reference, graph, 5, set())
            self.assertEqual(metrics["assembly_records"], 1)
            self.assertEqual(metrics["reference_100_recall"], 1.0)


if __name__ == "__main__":
    unittest.main()
