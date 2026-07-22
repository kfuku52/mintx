from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from bench import evaluate_spike_in as spike


class SpikeInEvaluationTests(unittest.TestCase):
    def test_alignment_and_abundance_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            paf = root_path / "hits.paf"
            paf.write_text(
                "q1\t100\t0\t100\t+\tt1\t100\t0\t100\t100\t100\t60\n"
                "q2\t100\t0\t100\t+\tt2\t100\t0\t100\t100\t100\t60\n"
            )
            metrics, assignments = spike.evaluate_alignments(
                paf,
                {"t1": 100, "t2": 100},
                {"q1": 100, "q2": 100},
                {"t1": "g1", "t2": "g2"},
            )
            self.assertEqual(metrics["spike_recall"], 1.0)
            self.assertEqual(metrics["spike_precision"], 1.0)
            self.assertEqual(metrics["chimera_rate"], 0.0)
            quant = root_path / "quant.sf"
            quant.write_text(
                "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                "q1\t100\t80\t90\t9\nq2\t100\t80\t10\t1\n"
            )
            self.assertAlmostEqual(
                spike.abundance_correlation(
                    quant, {"t1": 9.0, "t2": 1.0}, assignments
                ),
                1.0,
            )

    def test_roles_separate_structure_from_abundance(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "truth.tsv"
            path.write_text(
                "transcript\tgene\tconcentration\tstructural\tabundance\n"
                "sirv\tg1\t1\t1\t0\n"
                "ercc1\tercc1\t100\t0\t1\n"
                "ercc2\tercc2\t1\t0\t1\n"
            )
            truth = spike.read_truth_table(path)
            self.assertEqual(truth.structural_ids, {"sirv"})
            self.assertEqual(truth.abundance_ids, {"ercc1", "ercc2"})

    def test_precision_denominator_ignores_endogenous_records(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            paf = Path(root) / "hits.paf"
            paf.write_text(
                "sirv_record\t100\t0\t100\t+\tsirv\t100\t0\t100\t100\t100\t60\n"
            )
            metrics, _ = spike.evaluate_alignments(
                paf,
                {"sirv": 100, "ercc": 100},
                {"sirv_record": 100, "mouse_record": 100},
                {"sirv": "g1", "ercc": "ercc"},
                structural_ids={"sirv"},
            )
            self.assertEqual(metrics["assembly_records"], 2)
            self.assertEqual(metrics["spike_associated_records"], 1)
            self.assertEqual(metrics["spike_precision"], 1.0)

    def test_cross_gene_split_is_chimera(self) -> None:
        hits = [
            {"target": "t1", "qstart": 0, "qend": 100},
            {"target": "t2", "qstart": 100, "qend": 200},
        ]
        self.assertTrue(spike.is_cross_gene_chimera(hits, {"t1": "g1", "t2": "g2"}))

    def test_chimera_rate_uses_spike_associated_denominator(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            paf = Path(root) / "hits.paf"
            paf.write_text(
                "chim\t200\t0\t100\t+\tt1\t100\t0\t100\t100\t100\t60\n"
                "chim\t200\t100\t200\t+\tt2\t100\t0\t100\t100\t100\t60\n"
                "clean\t100\t0\t100\t+\tt1\t100\t0\t100\t100\t100\t60\n"
            )
            metrics, _ = spike.evaluate_alignments(
                paf,
                {"t1": 100, "t2": 100},
                {"chim": 200, "clean": 100, "endogenous": 100},
                {"t1": "g1", "t2": "g2"},
            )
            self.assertEqual(metrics["chimera_rate"], 0.5)
            self.assertAlmostEqual(metrics["chimera_global_rate"], 1 / 3)


if __name__ == "__main__":
    unittest.main()
