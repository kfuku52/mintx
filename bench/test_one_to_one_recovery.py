from __future__ import annotations

import itertools
import tempfile
import unittest
from pathlib import Path

from bench import one_to_one_recovery as recovery


class OneToOneRecoveryTests(unittest.TestCase):
    def test_every_three_by_three_graph_matches_exhaustive_assignment(self) -> None:
        queries = ["q1", "q2", "q3"]
        targets = ["a", "b", "c"]
        pairs = list(itertools.product(queries, targets))
        for mask in range(1 << len(pairs)):
            graph = {q: set() for q in queries}
            for bit, (q, t) in enumerate(pairs):
                if mask & (1 << bit):
                    graph[q].add(t)
            # Any partial assignment extends to a permutation when missing
            # edges are allowed to score zero.
            expected = max(
                sum(t in graph[q] for q, t in zip(queries, assignment))
                for assignment in itertools.permutations(targets)
            )
            self.assertEqual(recovery.matching_size(graph), expected, graph)

    def test_both_strands_secondary_hits_and_repeated_rows(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            paf = Path(temp) / "cdna.paf"
            paf.write_text(
                "q1\t110\t0\t100\t-\ta\t110\t10\t110\t95\t100\t60\n"
                "q1\t110\t0\t100\t-\ta\t110\t10\t110\t95\t100\t60\n"
                "q1\t110\t0\t100\t+\tb\t100\t0\t100\t95\t100\t0\ttp:A:S\n"
                "q2\t100\t0\t100\t+\tc\t100\t0\t100\t95\t100\t60\n"
                "q3\t100\t0\t100\t+\tc\t100\t0\t100\t99\t100\t60\n"
                "q4\t100\t0\t100\t+\ta\t110\t0\t100\t94\t100\t60\n"
                "q5\t100\t0\t100\t+\tother\t100\t0\t100\t100\t100\t60\n"
                "q6\t99\t0\t99\t+\tb\t100\t0\t99\t99\t99\t60\n"
                "q7\t120\t0\t100\t+\tb\t100\t0\t100\t100\t100\t60\n"
                "q8\t100\t0\t100\t+\td\t120\t0\t100\t100\t100\t60\n"
            )
            result = recovery.summarize(paf, {"a", "b", "c", "d"})
            self.assertEqual(result["eligible_targets"], 4)
            self.assertEqual(result["bi90"], {"queries": 3, "targets": 3, "one_to_one": 2})
            self.assertEqual(result["bi95"], {"queries": 2, "targets": 1, "one_to_one": 1})

    def test_simulated_truth_excludes_unsampled_transcripts(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "truth.fa"
            path.write_text(">t1 fragment_count=2\nACG\n>t2 fragment_count=0\nCT\n")
            self.assertEqual(recovery.sampled_transcripts(path), {"t1"})
            path.write_text(">unlabeled\nACG\n")
            with self.assertRaisesRegex(ValueError, "fragment_count"):
                recovery.sampled_transcripts(path)

    def test_thresholds_match_reference_evaluator(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            paf = Path(temp) / "cdna.paf"
            paf.write_text(
                "q1\t200\t10\t190\t+\ta\t200\t20\t200\t171\t180\t60\n"
                "q2\t200\t0\t190\t-\tb\t200\t10\t200\t190\t190\t60\n"
            )
            eligible = {"a", "b"}
            result = recovery.summarize(paf, eligible)
            standard = recovery.evaluate.reference_metrics(
                paf, {"a": 200, "b": 200}, {}, eligible
            )
            self.assertEqual(
                result["bi90"]["targets"],
                int(standard["expressed_bidirectional_90_recovered"]),
            )
            self.assertEqual(result["bi90"]["one_to_one"], 2)
            self.assertEqual(result["bi95"]["one_to_one"], 1)

    def test_empty_alignment(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            paf = Path(temp) / "empty.paf"
            paf.touch()
            result = recovery.summarize(paf, {"t1"})
            self.assertEqual(result["bi90"], {"queries": 0, "targets": 0, "one_to_one": 0})
