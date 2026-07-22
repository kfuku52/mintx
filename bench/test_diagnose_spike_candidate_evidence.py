from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from bench import diagnose_spike_candidate_evidence as diagnosis


class DiagnoseSpikeCandidateEvidenceTests(unittest.TestCase):
    def test_joins_path_evidence_and_marks_cross_gene_hits(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            truth = root / "truth.tsv"
            truth.write_text(
                "transcript\tgene\tconcentration\tstructural\tabundance\n"
                "S1\tG1\t1\t1\t0\n"
                "S2\tG2\t1\t1\t0\n"
            )
            confidence = root / "confidence.tsv"
            confidence.write_text(
                "transcript\ttier\tlength\tabundance\tread_support\tpair_support\t"
                "ambiguous_transitions\tmin_ambiguous_transition_support\t"
                "non_dominant_transitions\tunsupported_ambiguous_transitions\n"
                "q1\tdiscovery\t100\t0.1\t10\t2\t1\t3\t0\t0\n"
                "q2\tdiscovery\t100\t0.2\t20\t4\t2\t3\t1\t0\n"
            )
            paf = root / "hits.paf"
            paf.write_text(
                "q1\t100\t0\t100\t+\tS1\t100\t0\t100\t100\t100\t60\n"
                "q2\t100\t0\t50\t+\tS1\t100\t0\t50\t50\t50\t60\n"
                "q2\t100\t50\t100\t+\tS2\t100\t50\t100\t50\t50\t60\n"
            )
            rows = {row["transcript"]: row for row in diagnosis.diagnose(paf, truth, confidence)}
            self.assertEqual(rows["q1"]["full_truth_hit"], "True")
            self.assertEqual(rows["q1"]["cross_gene_chimera"], "False")
            self.assertEqual(rows["q2"]["cross_gene_chimera"], "True")
            self.assertEqual(rows["q2"]["pair_support"], "4")


if __name__ == "__main__":
    unittest.main()
