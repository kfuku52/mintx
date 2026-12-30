"""Independent population checks and schema-1 conditional dosage regressions."""

from dataclasses import replace
import math
import unittest

if __package__:
    from . import diversity_dosage as study
else:
    import diversity_dosage as study


def spectrum():
    return dict(all_depth_multiple_template_windows=36, multiple_template_windows=20,
                multiple_template_multiallelic=0, multiple_template_excess_haplotype_windows=0,
                depth_ge_50=3, low_maf_depth_ge_50=0, dosage_pattern=None,
                heterogeneous_excess=None, fits=[], all_depth_fits=[
                    dict(single_mode_maf=0.34, dosage_mean_log_likelihood={
                        "1/2": -4, "1/3": -2, "1/4": -3, "1/6": -5, "quarters": -6, "sixths": -7})
                    for _ in (0, 0.015)])


def conditional():
    return dict(replicated_by_depth=[16, 20], fits=[
        dict(rho=rho, mode_minus_mixed_or_uniform=3.5, mode_minus_high_background=1.5,
             equal_minus_two_to_one=-4.0) for rho in (0, 0.015)],
        minor_fraction_support=[0.3, 0.35], compatible_fractions=["1/3"],
        two_parent_ratio="2:1", abstention=None)


class Dosage(unittest.TestCase):
    def test_nullable_support_and_conflicts(self):
        check = study.profile.check_conditional
        old, new = spectrum(), conditional()
        check(new, old)
        for bad in (None, {}, new | dict(replicated_by_depth=[15, 21]), new | dict(fits=[]),
                    new | dict(two_parent_ratio=None), new | dict(two_parent_ratio="1:1"),
                    new | dict(two_parent_ratio=3), new | dict(abstention="unexpected"),
                    new | dict(minor_fraction_support=[0.4, 0.3]),
                    new | dict(minor_fraction_support=[0.3, math.nan]),
                    new | dict(minor_fraction_support=[False, 0.35]),
                    new | dict(compatible_fractions=["1/3", "1/3"]),
                    new | dict(compatible_fractions=["1/2"]), new | dict(compatible_fractions=[])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                check(bad, old)
        for key, value in (("rho", 0), ("mode_minus_mixed_or_uniform", 2.9),
                           ("equal_minus_two_to_one", -2), ("equal_minus_two_to_one", math.inf),
                           ("mode_minus_high_background", 0)):
            a, b = new["fits"]
            with self.subTest(field=key), self.assertRaises(ValueError):
                check(new | dict(fits=[a, b | {key: value}]), old)
        for change in (dict(multiple_template_excess_haplotype_windows=1),
                       dict(multiple_template_multiallelic=1), dict(dosage_pattern="1/2"),
                       dict(heterogeneous_excess=True)):
            with self.assertRaises(ValueError):
                check(new, old | change)
        abstained = new | dict(two_parent_ratio=None, abstention="extra_alleles_or_haplotypes")
        check(abstained, old | dict(multiple_template_multiallelic=1))
        sparse = new | dict(replicated_by_depth=[25, 11], fits=[], compatible_fractions=None,
                            minor_fraction_support=None, two_parent_ratio=None,
                            abstention="too_few_replicated_contexts")
        check(sparse, old | dict(multiple_template_windows=11))
        with self.assertRaises(ValueError):
            check(sparse | dict(compatible_fractions=[]), old | dict(multiple_template_windows=11))

    def test_primary_prefix_recounts_both_limits_and_a_partial_last_record(self):
        check = study.profile.check_catalog_prefix
        for primary, n, bases, limit in [
            ({"a": "T"}, 1, 1, False),
            ({"a": "G"*999999, "b": "GC"}, 1, 999999, True),
            ({"a": "C"*1000000}, 1, 1000000, True),
            ({i: "G" for i in range(4097)}, 4096, 4096, True),
        ]:
            cat = dict(transcripts=n, bases=bases, limit_reached=limit)
            check(cat, primary)
            for change in (dict(transcripts=n-1), dict(bases=bases+1), dict(limit_reached=not limit)):
                with self.assertRaises(ValueError):
                    check(cat | change, primary)

    def test_legacy_and_conditional_calls_score_the_same_truth_including_abstentions(self):
        evidence = dict(spectrum_fit=spectrum())
        row = dict(expected="2:1", modal_maf=1/3, shape="1/3", extra=0)
        legacy = row | study.observation(dict(evidence=evidence))
        self.assertEqual(legacy["reason"], "legacy")
        self.assertIsNone(legacy["conditional"])
        evidence["conditional_dosage"] = conditional()
        measured = row | study.observation(dict(evidence=evidence))
        total = study.summarize([measured, measured | dict(conditional=None, reason="uncertain"),
                                 measured | dict(conditional="1:1", dosage="1/3")])
        self.assertEqual(total["conditional"], dict(calls=2, abstain=1, correct=1, wrong=1,
                                                    off_design=None))
        self.assertEqual((total["gained"], total["lost"]), (1, 1))
        self.assertEqual(total["winner_all_binomial"]["correct"], 3)
        self.assertEqual(total["winner_deep_beta"]["abstain"], 3)
        self.assertAlmostEqual(total["free_all_beta"]["mae"], 0.34-1/3)
        self.assertEqual(total["free_deep_beta"], dict(n=0, mae=None))
        self.assertEqual(total["band_hits"], 3)
        risk = study.summarize([measured | dict(expected=None)])
        self.assertEqual(risk["conditional"]["off_design"], 1)
        self.assertIsNone(risk["conditional"]["correct"])

    def test_two_physical_designs_per_ratio_have_identical_observations(self):
        seed = 82371
        dip, pool = study.CASES["diploid"], study.CASES["twin_pool"]
        loci = study.panel.population(dip, seed, True)
        twins = study.panel.population(pool, seed, True)
        aab, three = study.parental(dip, loci, seed, True)
        ase = [replace(x, weights=(1-1/3, 1/3)) for x in loci]

        def observed(case, sources):
            return [(f.r1, f.q1, f.r2, f.q2) for f in study.reads.generate(case, seed, sources)]

        self.assertEqual(observed(dip, loci), observed(pool, twins))
        self.assertEqual(observed(aab, three), observed(dip, ase))
        single = study.reference("fixed", dip, loci)
        self.assertEqual(single["expected"], "1:1")
        self.assertGreater(single["heterozygous_donor_sites"], 0)
        self.assertEqual(study.reference("same_reads", pool, twins)["heterozygous_donor_sites"], 0)
        self.assertEqual(study.reference("fixed", aab, three)["expected"], "2:1")
        self.assertIsNone(study.reference("same_reads", dip, ase)["expected"])
        random_triploid = study.CASES["triploid"]
        nonparental = study.panel.population(random_triploid, seed, True)
        ref = study.reference("extra_paths", random_triploid, nonparental)
        self.assertEqual(ref["shape"], "1/3")
        self.assertGreater(ref["extra"], 0)
        with self.assertRaises(ValueError):
            study.reference("fixed", random_triploid, nonparental)

    def test_off_mode_loci_enter_the_denominator(self):
        seed = 82372
        case = study.CASES["diploid"]
        loci = study.panel.population(case, seed, True)
        case, sources = study.parental(case, loci, seed, True, 4)
        ref = study.reference("background", case, sources)
        self.assertEqual(ref["expected"], "2:1")
        self.assertLess(ref["modal_sites"], ref["biallelic"])
        with self.assertRaises(ValueError):
            study.reference("fixed", case, sources)
