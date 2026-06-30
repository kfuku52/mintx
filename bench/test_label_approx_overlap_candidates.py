#!/usr/bin/env python3
"""Tests for label_approx_overlap_candidates.py."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("label_approx_overlap_candidates.py")


def load_module():
    spec = importlib.util.spec_from_file_location("label_approx_overlap_candidates", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class LabelApproxOverlapCandidatesTest(unittest.TestCase):
    def test_labels_contained_and_mixed_candidate_sequences(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            truth = tmp_path / "truth.fa"
            truth.write_text(
                ">tx1 gene_id=g1 copy_group=c1\nAAAACCCCGGGG\n"
                ">tx2 gene_id=g2 copy_group=c2\nTTATCGATTAAC\n"
            )
            candidates = tmp_path / "candidates.tsv"
            candidates.write_text(
                "phase\tselected\tcandidate_sequence\n"
                "initial\ttrue\tAAAACCCC\n"
                "initial\ttrue\tAAAACCCCTTATCGAT\n"
                "initial\tfalse\t\n"
            )

            labeled = module.label_file(
                candidates,
                module.read_fasta_records(truth),
                4,
                "candidate_sequence",
                0.20,
            )

        self.assertIn("candidate_truth_class", labeled.fieldnames)
        contained, mixed, missing = labeled.rows
        self.assertEqual(contained["candidate_truth_class"], "contained")
        self.assertEqual(contained["candidate_truth_safe"], "1")
        self.assertEqual(contained["contained_transcripts"], "tx1")
        self.assertEqual(contained["contained_genes"], "g1")

        self.assertEqual(mixed["candidate_truth_class"], "kmer_mixed")
        self.assertEqual(mixed["candidate_truth_safe"], "0")
        self.assertEqual(mixed["kmer_multi_gene"], "1")
        self.assertEqual(mixed["kmer_hit_genes"], "g1,g2")

        self.assertEqual(missing["candidate_truth_class"], "missing_sequence")
        self.assertEqual(missing["candidate_truth_safe"], "0")


if __name__ == "__main__":
    unittest.main()
