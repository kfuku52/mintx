from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from bench import low_expression_paths as audit


def hit(query, target, left=0, right=180, qlen=200, matches=171, block=180):
    return (
        f"{query}\t{qlen}\t0\t{right-left}\t-\t{target}\t200\t{left}\t{right}"
        f"\t{matches}\t{block}\t0\ttp:A:S\n"
    )


class LowExpressionPathTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name) / "base"
        self.extra = Path(temp.name) / "extra"

    def test_expression_boundaries_and_allowed_ids(self):
        self.base.write_text("Name\tTPM\na\t0.99\nb\t1\nc\t4.999\nd\t5\ne\t2\n")
        self.extra.write_text("a\nb\nc\nd\n")
        self.assertEqual(
            audit.expression_groups(self.base, self.extra), ({"b", "c", "d"}, {"b", "c"})
        )
        for rows in ("Name\nx\n", "Name\tTPM\nx\tnan\n", "Name\tTPM\nx\t1\nx\t2\n"):
            self.base.write_text(rows)
            with self.assertRaises(ValueError):
                audit.expression_groups(self.base)

    def test_shared_hits_and_same_query_name_in_extra_file(self):
        self.base.write_text(hit("q", "a") * 2 + hit("q", "b") + hit("q", "high"))
        self.extra.write_text(hit("q", "a"))
        result = audit.summarize(self.base, {"a", "b", "high"}, {"a", "b"}, self.extra)
        self.assertEqual(result["low_direct"], 2)
        self.assertEqual(result["low_one"], 1)
        self.assertEqual(result["low_min"], 0)
        self.assertEqual(result["one90"], 1)
        self.assertEqual(result["extra_one90"], 1)
        self.assertEqual(result["extra_low_one"], 1)
        self.assertEqual(result["extra_low_ids"], [])

    def test_fixed_missed_cohort_and_union_of_fragments(self):
        self.base.write_text(
            hit("a", "short", 0, 100, 100, 95, 100) * 2
            + hit("b", "short", 70, 170, 100, 95, 100)
            + hit("c", "long", qlen=201)
            + hit("d", "weak", matches=170)
            + hit("e", "short", 101, 200, 99, 99, 99)
            + hit("f", "other")
        )
        self.extra.write_text(hit("g", "short", 80, 180, 100, 95, 100) + hit("h", "weak"))
        ids = {"short", "long", "weak"}
        result = audit.summarize(self.base, ids, ids, self.extra)
        self.assertEqual(result["low_direct"], 0)
        self.assertEqual(result["missed_union90"], 1)
        self.assertEqual(result["combined_missed_union90"], 3)
        self.assertEqual(result["extra_low_ids"], ["weak"])
        self.assertEqual(result["extra_low_one"], 1)
        self.assertEqual(result["extra_one90"], 1)

    def test_empty_baseline(self):
        self.base.write_text("")
        result = audit.summarize(self.base, {"a"}, set())
        self.assertEqual(result["eligible"], 1)
        self.assertEqual(result["low_one"], 0)
        self.assertEqual(result["missed_union90"], 0)
        self.assertNotIn("extra_one90", result)

    def test_inconsistent_reference_lengths(self):
        with self.assertRaises(ValueError):
            audit.covered90([(0, 100, 120), (50, 130, 130)])

    def test_exact_walk_on_both_strands_does_not_require_matching_output_length(self):
        sequence = "".join(random.Random(34).choices("ACGT", k=108))
        reverse = audit.exact_graph_paths.reverse
        gfa = self.base.with_name("graph.gfa")
        gfa.write_text(
            f"S\tu1\t{sequence[:43]}\n"
            f"S\tu2\t{reverse(sequence[28:79])}\n"
            f"S\tu3\t{sequence[64:]}\n"
            "L\tu1\t+\tu2\t-\t15M\n"
            "L\tu3\t-\tu2\t+\t15M\n"
        )
        reference = self.base.with_name("reference.fa")
        reference.write_text(
            f">forward\n{'A'*12}{sequence}\n>reverse\n{reverse(sequence)}{'G'*12}\n"
            f">too_short\n{'A'*13}{sequence}\n"
        )
        self.base.write_text("")
        self.extra.write_text(f">partial\n{sequence[:80]}\n")
        ids = {"forward", "reverse", "too_short"}
        inputs = (reference, gfa, self.extra, 15)
        result = audit.summarize(self.base, ids, ids, graph_inputs=inputs)
        self.assertEqual(
            result["continuous"], {"exact": 2, "in_output": 0, "absent_ids": ["forward", "reverse"]}
        )
        self.extra.write_text(f">long\n{'C'*80}{sequence}{'A'*80}\n")
        result = audit.summarize(self.base, ids, ids, graph_inputs=inputs)
        self.assertEqual(result["continuous"]["in_output"], 2)
        self.assertEqual(result["continuous"]["absent_ids"], [])
        # All bases are still present, but losing a link breaks the walk.
        gfa.write_text(gfa.read_text().replace("15M", "14M", 1))
        result = audit.summarize(self.base, ids, ids, graph_inputs=inputs)
        self.assertEqual(result["continuous"]["exact"], 0)

    def test_cycle_can_repeat_without_matching_a_mismatch(self):
        self.base.write_text("S\tu1\tAAAAAAAAAAAAAAAA\nL\tu1\t+\tu1\t+\t15M\n")
        refs = {"ok": "A" * 100, "broken": "A" * 75 + "C" + "A" * 24, "short": "A" * 99}
        self.assertEqual(audit.exact_graph_paths.graph_matches(refs, self.base, 15), {"ok"})
        with self.assertRaises(ValueError):
            audit.exact_graph_paths.graph_matches(refs, self.base, 0)

    def test_graph_only_usage_requires_links_in_the_correct_orientation(self):
        rng = random.Random(9)
        sequence = "".join(rng.choices("ACGT", k=135))
        first, middle, last = sequence[:55], sequence[40:95], sequence[80:]
        graph = (
            f"S\tu1\t{first}\nS\tu2\t{middle}\nS\tu3\t{last}\n"
            "L\tu1\t+\tu2\t+\t15M\nL\tu2\t+\tu3\t+\t15M\n"
        )
        ref = self.base.with_name("reference.fa")
        ref.write_text(f">id\n{sequence}\n")
        assembly = self.base.with_name("tx.fa")
        self.base.write_text("")
        cases = [
            ("P\ta\tu1+,u2+\t15M\n", "unused_segment", [sequence[:95]]),
            ("P\ta\tu1+,u2+\t15M\nP\tb\tu3+\t*\n", "unused_link", [sequence[:95], last]),
            (
                "P\ta\tu2-,u1-\t15M\nP\tb\tu2+,u3+\t15M\n",
                "used_links",
                [audit.exact_graph_paths.reverse(sequence[:95]), sequence[40:]],
            ),
        ]
        for paths, label, records in cases:
            with self.subTest(label=label):
                self.extra.write_text(graph + paths)
                assembly.write_text("".join(f">{i}\n{seq}\n" for i, seq in zip("ab", records)))
                result = audit.summarize(
                    self.base, {"id"}, {"id"}, graph_inputs=(ref, self.extra, assembly, 15),
                    path_usage=True,
                )
                usage = result["continuous"]["path_usage"]
                self.assertEqual(usage[label], ["id"])
                self.assertEqual(sum(map(len, usage.values())), 1)
        self.extra.write_text(graph)
        with self.assertRaisesRegex(ValueError, "P records"):
            audit.exact_graph_paths.classify_absent({"id": sequence}, self.extra, 15)

    def test_used_link_alternative_wins_over_first_unused_walk(self):
        sequence = "".join(random.Random(32).choices("ACGT", k=120))
        graph = "".join(
            f"S\tu{i}\t{sequence[:72]}\nS\tu{i+1}\t{sequence[57:]}\n"
            f"L\tu{i}\t+\tu{i+1}\t+\t15M\n"
            for i in (1, 3)
        )
        self.base.write_text(
            graph + "P\ta\tu1+\t*\nP\tb\tu2+\t*\nP\tc\tu3+,u4+\t15M\n"
        )
        result = audit.exact_graph_paths.classify_absent({"id": sequence}, self.base, 15)
        self.assertEqual(result, {"used_links": ["id"], "unused_link": [], "unused_segment": []})
