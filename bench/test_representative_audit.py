"""Synthetic Phase 1 RNA alignments. No reference data or aligner required."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import one_to_one_recovery, representative_audit
else:
    import one_to_one_recovery
    import representative_audit


HEADER = "transcript\trepresentative\tlength\torf_aa\n"


def hit(q, t, start=0, end=1000, *, length=None, matches=None):
    block = end - start
    return (f"{q}\t{length or block}\t0\t{block}\t-\t{t}\t1000\t{start}\t{end}\t"
            f"{block if matches is None else matches}\t{block}\t0\n")


class AuditTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.paf = root / "full.rna.paf"
        self.eligible = root / "eligible.json"
        self.mapping = root / "map.tsv"
        self.output = root / "audit.json"

    def inputs(self, targets, rows, groups, absent=()):
        self.eligible.write_text(json.dumps(list(targets)))
        self.paf.write_text("".join(rows))
        lengths = {q: size for q, size, _ in (line.split("\t", 2) for line in rows)}
        lengths.update(dict.fromkeys(absent, 1000))
        self.mapping.write_text(HEADER + "".join(
            f"{q}\t{groups.get(q, q)}\t{size}\t0\n" for q, size in lengths.items()))

    def audit(self):
        return representative_audit.audit(self.paf, self.eligible, self.mapping)

    def test_competition_and_representative_tradeoff(self):
        # r must use its secondary hit to free A for s. Two groups can
        # recover C only once, while m's group cannot keep both D and E.
        secondary = hit("r", "B", end=900, length=1000, matches=855).rstrip() + "\ttp:A:S\n"
        rows = [hit("r", "A"), secondary, hit("s", "A"), hit("a", "C"), hit("b", "C"),
                hit("m", "D", end=950, length=1000), hit("n", "E")]
        self.inputs("ABCDE", rows, {"a": "x", "b": "y", "n": "m"}, absent=["x", "y"])
        subprocess.run([sys.executable, "-BS", representative_audit.__file__, "--paf", self.paf,
                        "--eligible", self.eligible, "--map", self.mapping, "--output", self.output],
                       check=True)
        report = json.loads(self.output.read_text())
        full, reps = report["full"], report["representatives"]
        frozen = one_to_one_recovery.summarize(self.paf, set("ABCDE"))
        for key in ("bi90", "bi95"):
            self.assertEqual({k: full[key][k] for k in frozen[key]}, frozen[key])
        self.assertEqual(full["bi90"]["one_to_one"], 5)
        self.assertEqual(full["bi90"]["multi_target_queries"], 1)
        self.assertEqual(full["bi95"]["one_to_one"], 4)
        self.assertEqual(reps["bi90"]["one_to_one"], 3)
        self.assertEqual(reps["bi90"]["f1_percent"], 60)
        self.assertEqual(reps["bi95"]["one_to_one"], 2)
        self.assertEqual(report["groups"]["bi90"], dict(
            lost_matches=2, one_per_group_upper_bound=4, recoverable_by_reselection=1,
            loss_from_grouping=1, groups_with_only_nonrep_hits=2,
            groups_with_alternatives_to_rep_hits=1,
            groups_matching_multiple_targets=1, groups_with_distinct_unambiguous_targets=1))
        self.paf.write_text("".join(reversed(rows)))
        self.assertEqual(report, self.audit())

    def test_swap_can_help_even_when_every_representative_has_a_hit(self):
        rows = [hit("r", "A"), hit("n", "B"), hit("s", "A"),
                hit("u", "B"), hit("u", "C"), hit("v", "B"), hit("v", "C")]
        self.inputs("ABC", rows, {"n": "r", "v": "u"})
        groups = self.audit()["groups"]["bi90"]
        self.assertEqual(groups["groups_with_only_nonrep_hits"], 0)
        self.assertEqual(groups["groups_matching_multiple_targets"], 2)
        self.assertEqual(groups["groups_with_distinct_unambiguous_targets"], 1)
        self.assertEqual(groups["recoverable_by_reselection"], 1)
        self.assertEqual(groups["loss_from_grouping"], 0)

    def test_interval_patterns_recomputed_on_representatives(self):
        rows = [
            hit("a", "A", 0, 900), hit("a2", "A", 100, 1000),
            # Only the union of the two full intervals contains "extends".
            hit("inside", "A", 200, 300, matches=95), hit("extends", "A", 80, 910),
            hit("b", "B", 0, 500), hit("b", "B", 0, 500), hit("copy", "B", 0, 500),
            hit("right", "B", 400, 900),  # 90% union with overlap
            hit("c", "C", 0, 450), hit("c2", "C", 550, 1000),  # disjoint
            hit("d", "D", 0, 500), hit("d2", "D", 300, 800),  # only 80% union
            hit("amb", "E", 0, 500), hit("amb", "F", 0, 500), hit("e", "E", 500, 1000),
            hit("repeat", "F", 0, 500), hit("repeat", "F", 500, 1000),
            hit("lowq", "G", end=899, length=1000), hit("weak", "G", end=100, matches=94),
            hit("short", "G", end=99), hit("outside", "Z")]
        self.inputs("ABCDEFG", rows, {"a": "inside", "a2": "inside", "right": "b"}, ["absent"])
        report = self.audit()
        full, reps = report["full"], report["representatives"]
        expected = dict(contained_partial=2, complementary_partial=4, other_partial=6,
                        redundant_full=1, other_alignment=1, no_qualifying_alignment=4)
        self.assertEqual(full["partial"], 12)
        self.assertEqual(full["surplus_by_pattern_bi90"], expected)
        self.assertEqual(full["interval_evidence"], dict(
            partial_contained_by_full=1, noncontained_partial_overlapping_full=1,
            partial_multiple_targets=1, partial_multiple_intervals_one_target=1,
            complementary_targets=2, complementary_targets_with_overlap=1))
        expected.update(complementary_partial=2, other_partial=7, redundant_full=0)
        self.assertEqual(reps["surplus_by_pattern_bi90"], expected)
        for stats in (full, reps):
            self.assertEqual(sum(stats["surplus_by_pattern_bi90"].values()),
                             stats["bi90"]["surplus"])

    def test_empty_paf_and_invalid_inputs(self):
        self.inputs("A", [], {}, ["r"])
        self.assertEqual(self.audit()["full"]["surplus_by_pattern_bi90"]["no_qualifying_alignment"], 1)
        row = "r\tr\t1000\t0\n"
        cases = [(self.eligible, value) for value in ('[]', '["A", "A"]', '{}', '[""]')]
        cases.append((self.mapping, row))
        cases += [(self.mapping, HEADER + value) for value in (
            "", row * 2, "r\tx\t1000\t0\n", "r\tr\t0\t0\n", "r\tr\t1000\t-1\n", "r\tr\t1000\n",
            "r\tx\t1000\t0\nx\tr\t1000\t0\n", "r\tr\t1000\t400\n")]
        cases += [(self.paf, value) for value in (
            "broken\n", hit("unknown", "Z"), hit("r", "A", length=999),
            hit("r", "A", start=-1, length=1000), hit("r", "A", matches=1001),
            hit("r", "A") + hit("r", "A").replace("A\t1000", "A\t1001"))]
        for path, value in cases:
            with self.subTest(path=path.name, value=value):
                original = path.read_text()
                path.write_text(value)
                with self.assertRaises(ValueError):
                    self.audit()
                path.write_text(original)


if __name__ == "__main__":
    unittest.main()
