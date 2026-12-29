"""Independent checks on nearby evidence, fixed layouts and paired accounting."""

from dataclasses import replace
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

if __package__:
    from . import diversity_nearby as study, diversity_profile as profile
else:
    import diversity_nearby as study
    import diversity_profile as profile


def check(value, *, callable_count=4, informative=2, extra=1, h=0.25, pi=0.125):
    phase = dict(windows=dict(interior_bases=31, callable=callable_count), informative=informative)
    metrics = dict(biallelic_site_fraction=dict(value=h), expressed_pi=dict(value=pi),
                   phased_more_than_two_fraction=dict(numerator=extra))
    profile.check_nearby(dict(nearby_variation=value, phase=phase), metrics)


VALID = dict(window_count=1, variable_positions=3, central_positions=28, pair_difference_sum=1.5,
             variable_fraction=3/28, pi_contribution=1.5/28,
             biallelic_plus_nearby=0.25+3/28, pi_plus_nearby=0.125+1.5/28)


class Nearby(unittest.TestCase):
    def test_only_absence_is_legacy(self):
        profile.check_nearby({}, {})
        check(VALID)
        for bad in (None, [], {}, VALID | {"extra": 0}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                check(bad)
        for key in VALID:
            with self.subTest(key=key), self.assertRaises(ValueError):
                check({k: v for k, v in VALID.items() if k != key})
            for bad in (None, math.inf, math.nan, True, -1, "1", VALID[key]+1):
                with self.subTest(key=key, bad=bad), self.assertRaises(ValueError):
                    check(VALID | {key: bad})

    def test_support_and_pair_bounds(self):
        for delta in (dict(window_count=1.0), dict(window_count=0), dict(central_positions=28.0),
                      dict(variable_positions=0), dict(variable_positions=8)):
            with self.assertRaises(ValueError):
                check(VALID | delta)
        for delta in (dict(extra=2), dict(informative=0), dict(callable_count=3)):
            with self.assertRaises(ValueError):
                check(VALID, **delta)
        for total in (0, 0.001, 1.8):
            with self.assertRaises(ValueError):
                check(VALID | dict(pair_difference_sum=total, pi_contribution=total/28,
                                   pi_plus_nearby=0.125+total/28))

    def test_missing_zero_and_unrepresentable_sums(self):
        empty = dict(window_count=0, variable_positions=0, central_positions=0,
                     pair_difference_sum=0., variable_fraction=None, pi_contribution=None,
                     biallelic_plus_nearby=None, pi_plus_nearby=None)
        check(empty, callable_count=0, informative=0, extra=0)
        for key in ("variable_fraction", "pi_contribution",
                    "biallelic_plus_nearby", "pi_plus_nearby"):
            with self.assertRaises(ValueError):
                check(empty | {key: 0}, callable_count=0, informative=0, extra=0)
        check(empty | dict(central_positions=28, variable_fraction=0, pi_contribution=0,
                           biallelic_plus_nearby=0.25, pi_plus_nearby=0.125))
        for key, field, increment in [("biallelic_plus_nearby", "h", 3/28),
                                      ("pi_plus_nearby", "pi", 1.5/28)]:
            check(VALID | {key: 1}, **{field: 1-increment})
            for raw in (1, None):
                check(VALID | {key: None}, **{field: raw})
                with self.assertRaises(ValueError):
                    check(VALID | {key: 1}, **{field: raw})

    def test_fixed_design_and_matched_loci(self):
        cases = {(layout, setting, case.variation): case
                 for layout, setting, case in study.designs()}
        core = {(layout, "ordinary", v) for layout in ("separated", "uniform", "clustered", "pairs")
                for v in (0.002, 0.005, 0.01, 0.02)}
        controls = {(name, "ordinary", 0) for name in ("homo", "paralog", "isoform", "repeat")}
        stress = {("uniform", name, 0.01) for name in ("noisy", "clean", "imbalance")}
        self.assertEqual(cases.keys(), core | controls | stress | {("uniform", "ordinary", 0.04)})
        self.assertEqual(len(list(study.designs())), 24)
        seed = 98101
        original = {c.name: c for c in study.panel.FULL}
        base = study.panel.population(cases["homo", "ordinary", 0], seed, False)
        for (layout, setting, v), case in cases.items():
            self.assertEqual((case.donors, case.ploidy, case.read_length, case.declare),
                             (1, 2, 100, True))
            if not v or setting != "ordinary":
                source = layout if not v else setting
                self.assertEqual(case, replace(original[source], declare=True))
            loci = study.population(layout, case, seed)
            self.assertEqual((len(loci), sum(x.fragments for x in loci)), (40, 9600))
            if not v:
                self.assertFalse(any(x.sites for x in loci))
            elif layout == "separated":
                self.assertEqual(loci, study.panel.population(case, seed, False))
            else:
                for x, b in zip(loci, base, strict=True):
                    self.assertEqual(replace(x, copies=b.copies, weights=b.weights), b)
                    self.assertEqual(x.copies[0], b.copies[0])
                    self.assertEqual(len(x.sites), round(v*x.length))
                    self.assertTrue(all(35 <= p < x.length-35 for p in x.sites))
                    for p in x.sites:
                        dna = study.panel.DNA.replace(x.copies[0][p], "")
                        alt = study.panel.stream(seed, x.index, f"base{p}").sample(dna, 2)[0]
                        self.assertEqual(x.copies[1][p], alt)
                if setting == "imbalance":
                    self.assertTrue(all(min(x.weights) == 0.08 for x in loci))
                else:
                    self.assertTrue(all(x.weights == (0.5, 0.5) for x in loci))

    def test_pair_draw_order_and_cumulative_rounding(self):
        # The first two 900-base loci have just two sites each at 0.2%.
        case = study.panel.Case("clustered", variation=0.002)
        sparse = study.population("clustered", case, 98101)
        self.assertEqual(sparse[1].sites, (776, 777))
        self.assertEqual(sparse[0].sites, study.population("uniform", case, 98101)[0].sites)
        for layout, expected in [
            ("uniform", (191, 341, 378, 532, 540, 633, 712, 736, 776)),
            ("clustered", (83, 193, 341, 344, 380, 534, 740, 752, 780)),
            ("pairs", (83, 86, 215, 341, 344, 382, 394, 740, 752)),
        ]:
            loci = study.population(layout, replace(case, variation=0.01), 98101)
            self.assertEqual(loci[0].sites, expected)

    def test_signed_bias_missing_and_absolute_error(self):
        rows = []
        for bias in (0.1, -0.2, None):
            row = dict(true_h=0.5, true_pi=0.3)
            for name, target in study.ESTIMATES.items():
                error = None if name == "pi_plus_nearby" else bias
                row[name] = row[target]+error if error is not None else None
                row[name+"_bias"] = error
            rows.append(row)
        result = study.summarize(rows)
        self.assertEqual(result["samples"], 3)
        self.assertEqual(result["expressed_pi_missing"], 1)
        self.assertAlmostEqual(result["biallelic_plus_nearby_bias"], -0.05)
        self.assertAlmostEqual(result["biallelic_site_fraction_mae"], 0.15)
        self.assertEqual(result["pi_plus_nearby_missing"], 3)
        self.assertIsNone(result["pi_plus_nearby_mae"])

    def test_stale_output_refused_before_generation(self):
        with TemporaryDirectory() as root, patch.object(study, "sample") as sample:
            path = Path(root)/"samples.tsv"
            path.write_text("preserve")
            with self.assertRaises(FileExistsError):
                study.main(["--mintx", sys.executable, "--seeds", "98101", "--output", root])
            sample.assert_not_called()
            self.assertEqual(path.read_text(), "preserve")


if __name__ == "__main__":
    unittest.main()
