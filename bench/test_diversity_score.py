"""Hand-constructed assembly outcomes with fixed known answers."""

import random
import unittest

if __package__:
    from .diversity_io import paired_fasta, reverse
    from .diversity_panel import DNA, Locus
    from .diversity_score import Scorer, matching, trajectory
else:
    from diversity_io import paired_fasta, reverse
    from diversity_panel import DNA, Locus
    from diversity_score import Scorer, matching, trajectory


def edit(seq, positions, base=None):
    result = list(seq)
    for pos in positions:
        result[pos] = base or DNA[(DNA.index(seq[pos]) + 1) % 4]
    return "".join(result)


class Score(unittest.TestCase):
    def setUp(self):
        rng = random.Random(87)
        self.a = "".join(rng.choices(DNA, k=300))
        self.other = "".join(rng.choices(DNA, k=300))
        self.sites = [38, 60, 135, 265]
        self.b = edit(self.a, self.sites)
        self.mosaic = edit(self.a, self.sites[2:])
        self.locus = Locus(0, 0, (self.a, self.b), (0.5, 0.5), 40, ("low", "target"))
        self.scorer = Scorer([self.locus], 100)

    def totals(self, seq):
        return self.scorer.score({"q": seq}).totals

    def test_perfect_both_strands(self):
        t = self.scorer.score({"q": self.a, "r": reverse(self.b)}).totals
        self.assertEqual((t["exact_f1"], t["near_f1"], t["phase_near_f1"]), (1, 1, 1))
        self.assertEqual((t["low_exact"], t["target_near"], t["reverse_records"]), (2, 2, 1))
        self.assertEqual((t["adjacent_pairs"], t["adjacent_switches"], t["consistent"]), (6, 0, 2))
        self.assertEqual((t["aligned_bases"], t["nearest_errors"]), (600, 0))

    def test_mosaic_and_imperfect_reverse(self):
        for seq in (self.mosaic, reverse(self.mosaic), reverse(edit(self.mosaic, [175]))):
            t = self.totals(seq)
            self.assertEqual((t["near_full"], t["near_records"], t["mosaics"]), (1, 0, 1))
            self.assertEqual((t["adjacent_pairs"], t["adjacent_switches"]), (3, 1))
            self.assertAlmostEqual(t["adjacent_switch_rate"], 1/3)
            self.assertEqual((t["local_pairs"], t["intermediate_switches"], t["distant_pairs"]),
                             (1, 1, 1))
            # All three earlier sites are >=100 bases from the final one.
            self.assertEqual((t["all_distant_pairs"], t["all_distant_switches"]), (3, 2))
        self.assertEqual((t["nonallelic_errors"], t["nearest_errors"]), (1, 3))

    def test_known_and_unknown_positions(self):
        t = self.totals(edit(self.mosaic, [60], "N"))
        self.assertEqual((t["called_sites"], t["unknown_sites"], t["third_alleles"]), (3, 1, 0))
        self.assertEqual((t["adjacent_pairs"], t["adjacent_switches"], t["mosaics"]), (1, 0, 1))
        # No bridging across an uncalled middle marker. A third base is an error.
        c = next(b for b in DNA if b not in (self.a[60], self.b[60]))
        t = self.totals(edit(self.a, [60], c))
        self.assertEqual((t["near_records"], t["third_alleles"], t["unresolved"]), (0, 1, 1))
        self.assertEqual(t["consistent"], 0)
        self.assertEqual(self.totals(edit(self.a, [120]))["near_one_to_one"], 1)
        self.assertEqual(self.totals(edit(self.a, [120], "N"))["near_one_to_one"], 0)

    def test_global_polyploid_incompatibility_without_adjacent_switch(self):
        # Observed 0000. 0010 and 1000 explain each adjacent pair, neither explains all.
        haps = (edit(self.a, [135]), edit(self.a, [38]), edit(self.a, [60, 265]))
        x = Locus(0, 0, haps, (1/3,)*3, 90)
        t = Scorer([x], 100).score({"q": self.a}).totals
        self.assertEqual((t["adjacent_pairs"], t["adjacent_switches"]), (3, 0))
        self.assertEqual((t["mosaics"], t["near_records"], t["nearest_errors"]), (1, 0, 1))

    def test_reciprocal_ninety_percent_and_partial_switches(self):
        for seq, expected in [(self.a[30:], 1), (self.a[:269], 0),
                              (self.a + "A"*33, 1), (self.a + "A"*34, 0)]:
            t = self.totals(seq)
            self.assertEqual((t["exact_one_to_one"], t["near_one_to_one"]), (0, expected))
        t = self.totals(self.mosaic[10:170])
        self.assertEqual((t["near_full"], t["adjacent_pairs"], t["adjacent_switches"]), (0, 2, 1))

    def test_duplicates_and_unmapped_in_f1(self):
        t = self.scorer.score({"a": self.a, "b": self.a, "c": reverse(self.a),
                               "d": self.other}).totals
        self.assertEqual((t["outputs"], t["exact_records"], t["exact_one_to_one"]), (4, 3, 1))
        self.assertEqual(t["near_one_to_one"], 1)
        self.assertAlmostEqual(t["near_f1"], 1/3)
        self.assertAlmostEqual(t["exact_precision"], 0.25)
        self.assertEqual(t["unassigned"], 1)

    def test_between_gene_join(self):
        other = Locus(1, 1, (self.other,), (1,), 90, ("paralog",))
        scorer = Scorer([self.locus, other], 100)
        for right in [self.other[150:], reverse(self.other[150:])]:
            t = scorer.score({"q": self.a[:150] + right, "clean": self.other}).totals
            self.assertEqual((t["chimeras"], t["paralog_exact"], t["near_one_to_one"]), (1, 1, 1))
            self.assertEqual(t["chimera_fraction"], 0.5)
        same = Locus(1, 0, (self.other,), (1,), 90, ("isoform",))
        t = Scorer([self.locus, same], 100).score({"q": self.a[:150]+self.other[150:]}).totals
        self.assertEqual(t["chimeras"], 0)

    def test_one_to_one_augmenting_path_and_near_identity(self):
        graph = {"a": {1, 2}, "b": {1, 3}, "c": {1, 3}}
        self.assertEqual(len(matching(graph)), 3)
        self.assertEqual(matching(graph)[2], "a")
        other = Locus(1, 1, (edit(self.a, [150]),), (1,), 90, ("paralog",))
        t = Scorer([self.locus, other], 100).score({"x": self.a, "y": other.copies[0]}).totals
        self.assertEqual((t["exact_one_to_one"], t["near_one_to_one"]), (2, 2))
        self.assertEqual(t["chimeras"], 0)

    def test_no_second_credit_for_duplicate_or_worse_paralog(self):
        other = Locus(1, 1, (edit(self.a, [150]),), (1,), 90, ("paralog",))
        scorer = Scorer([self.locus, other], 100)
        t = scorer.score({"a": self.a, "b": self.a, "c": reverse(self.a),
                          "d": edit(self.a, [100])}).totals
        self.assertEqual((t["near_one_to_one"], t["duplicate_outputs"], t["paralog_near"]), (1, 2, 0))
        self.assertEqual(t["near_f1"], 2/7)

    def test_missing_discriminator_is_only_compatible_recovery(self):
        haps = (self.a, edit(self.a, [2]), edit(self.a, [50, 70]))
        locus = Locus(0, 0, haps, (1/3,)*3, 90)
        t = Scorer([locus], 100).score({"x": self.a[3:], "y": reverse(self.a[3:])}).totals
        self.assertEqual((t["near_records"], t["near_one_to_one"], t["phase_near_one_to_one"]),
                         (2, 1, 0))
        self.assertEqual((t["phase_near_precision"], t["phase_near_recall"], t["phase_near_f1"]),
                         (0, 0, 0))
        self.assertEqual((t["phase_targets"], t["phase_eligible_near"],
                          t["phase_eligible_near_recall"]), (3, 1, 1/3))

    def test_fixed_pair_transitions(self):
        before = {"a": self.mosaic, "b": reverse(self.a), "c": self.b}
        after = {"a": self.b, "b": reverse(self.mosaic), "c": edit(self.b, [60], "N")}
        original = self.scorer.score(before)
        changed = self.scorer.score(after, self.scorer.layout(before))
        t = trajectory(original, changed)
        self.assertEqual((t["common_pairs"], t["lost_pairs"], t["gained_pairs"]), (7, 2, 0))
        self.assertEqual((t["made_concordant"], t["made_discordant"]), (1, 1))
        self.assertEqual((t["mosaics_removed"], t["mosaics_introduced"]), (1, 1))

    def test_empty_and_ambiguous(self):
        t = self.scorer.score({}).totals
        self.assertEqual(t["near_f1"], 0)
        self.assertIsNone(t["adjacent_switch_rate"])
        other = Locus(1, 1, (self.a,), (1,), 90)
        t = Scorer([self.locus, other], 100).score({"q": self.a}).totals
        self.assertEqual((t["ambiguous"], t["assigned"], t["exact_one_to_one"]), (1, 0, 1))
        self.assertIsNone(t["mosaic_fraction"])

    def test_erased_evidence_is_not_a_repair(self):
        before = {"a": self.mosaic}
        masked = {"a": edit(self.mosaic, [135, 265], "N")}
        t = trajectory(self.scorer.score(before), self.scorer.score(masked, self.scorer.layout(before)))
        self.assertEqual((t["mosaics_removed"], t["mosaics_lost_support"]), (0, 1))
        self.assertEqual((t["made_concordant"], t["lost_pairs"]), (0, 2))

    def test_suffix_order_orientation_and_length(self):
        original = {"tx1": self.a, "tx2": self.b}
        alt = {"tx1.phased": self.b, "tx2.phased": self.b}
        self.assertEqual(paired_fasta(original, alt, product=True)["tx1"], self.b)
        for bad in (original, dict(reversed(list(alt.items()))),
                    alt | {"tx1.phased": reverse(self.a)}, alt | {"tx1.phased": self.a[:-1]},
                    {"tx1.phased": self.a}, {"tx1.phased.phased": self.a, "tx2.phased": self.b}):
            with self.assertRaises(ValueError):
                paired_fasta(original, bad, product=True)


if __name__ == "__main__":
    unittest.main()
