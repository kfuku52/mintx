from __future__ import annotations

import itertools
import tempfile
import unittest
from pathlib import Path

from bench import simulated_end_matches as audit


class SimulatedEndMatchesTests(unittest.TestCase):
    def setUp(self) -> None:
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.truth = root / "truth.fa"
        self.truth.write_text(
            ">a fragment_count=1\nAAACCC\n>a2 fragment_count=3\nAAATGT\n"
            ">b fragment_count=4\nGATCTT\n>c fragment_count=5\nCCCTGA\n"
            ">absent fragment_count=0\nTATATA\n"
        )
        self.genes = root / "genes.tsv"
        self.genes.write_text("a\tA\na2\tA\nb\tB\nc\tC\n")
        self.assembly = root / "assembly.fa"
        self.assembly.write_text(
            ">a1\nAAACCC\n>a2\nGGGTTT\n>mixed\nAAACTT\n>ambiguous\nCCCCTT\n"
            ">uncalled\nNNNAAG\n>short\nAG\n>unused\nTATATA\n>same\nCTTGAT\n"
        )

    def test_only_unique_genes_at_both_ends_can_disagree(self) -> None:
        empty = self.assembly.with_name("empty.fa")
        empty.touch()
        results = audit.summarize(
            self.truth, self.genes, {"first": self.assembly, "empty": empty}, (3, 6)
        )
        self.assertEqual(results["sampled_transcripts"], 4)
        first = results["assemblies"]["first"]
        self.assertEqual(first["records"], 8)
        self.assertEqual(first["duplicates"], 1)
        self.assertEqual(first["exact_transcripts"], 1)
        self.assertEqual(
            first["ends"]["3"],
            {"both_ends_match": 5, "both_ends_unique": 2, "distinct_gene_ends": 1},
        )
        self.assertEqual(first["ends"]["6"]["both_ends_match"], 2)
        self.assertEqual(first["ends"]["6"]["distinct_gene_ends"], 0)
        self.assertEqual(results["assemblies"]["empty"]["exact_transcripts"], 0)

    def test_same_palindromic_end_on_independent_genes_is_ambiguous(self) -> None:
        hits = audit.end_hits(
            {"a": "CATAT", "b": "ATATG"},
            {"a": "one", "b": "two"},
            {"first": ["ATATGAGA"], "second": ["TCTCATAT"]},
            4,
        )
        self.assertEqual(hits["ATAT"], {"one", "two"})
        self.assertIs(hits["GAGA"], hits["TCTC"])
        self.assertNotIn("CATA", hits)

    def test_short_end_index_matches_exhaustive_search_on_both_strands(self) -> None:
        genes = audit.gene_map(self.genes)
        truth = {q: s for q, s in audit.sequences(self.truth).items() if q in genes}
        for k in (1, 2, 3, 4):
            words = ["".join(t) for t in itertools.product("ACGT", repeat=k)]
            hits = audit.end_hits(truth, genes, {"all": words}, k)
            for word in words:
                expected = {
                    genes[q]
                    for q, seq in truth.items()
                    if word in seq or word in audit.revcomp(seq)
                }
                self.assertEqual(hits[word], expected, word)

    def test_invalid_or_missing_assignments_are_errors(self) -> None:
        for rows, reason in [
            ("a\tA\n", "missing gene"),
            ("a\tA\na\tA\n", "duplicate gene"),
            ("a\t.\n", "expected transcript"),
            ("a A\n", "expected transcript"),
        ]:
            self.genes.write_text(rows)
            with self.subTest(rows=rows), self.assertRaisesRegex(ValueError, reason):
                audit.summarize(self.truth, self.genes, {"test": self.assembly}, (3,))

    def test_invalid_bases_duplicate_ids_and_zero_length_are_errors(self) -> None:
        self.assembly.write_text(">id\nACA\n>id\nCGA\n")
        with self.assertRaisesRegex(ValueError, "duplicate sequence"):
            audit.sequences(self.assembly)
        self.assembly.write_text(">id\nAXT\n")
        with self.assertRaisesRegex(ValueError, "expected DNA"):
            audit.sequences(self.assembly)
        with self.assertRaisesRegex(ValueError, "positive"):
            audit.summarize(self.truth, self.genes, {"test": self.assembly}, (0,))


if __name__ == "__main__":
    unittest.main()
