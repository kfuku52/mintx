"""Population, read and finite-sample checks independent of the product."""

from collections import Counter
from dataclasses import replace
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from .diversity_io import fresh, reverse
    from .diversity_panel import FULL, SMALL, population
    from .diversity_reads import ADAPTER, audit, generate, write_reads
    from .diversity_runtime import prefix
    from .diversity_truth import finite_pi, population_site, shape, truth
else:
    from diversity_io import fresh, reverse
    from diversity_panel import FULL, SMALL, population
    from diversity_reads import ADAPTER, audit, generate, write_reads
    from diversity_runtime import prefix
    from diversity_truth import finite_pi, population_site, shape, truth


CASES = {c.name: c for c in FULL}


def sample(name, seed=31):
    case = CASES[name]
    loci = population(case, seed, True)
    reads = generate(case, seed, loci)
    return case, loci, reads


class Panel(unittest.TestCase):
    def test_fixed_design_and_nested_panels(self):
        self.assertEqual(len(CASES), len(FULL))
        self.assertTrue(set(SMALL) <= set(FULL))
        for c in FULL:
            loci = population(c, 79, True)
            self.assertEqual(sum(x.fragments for x in loci), 2400)
            self.assertTrue(all(len(x.copies) == c.donors*c.ploidy for x in loci))
            if c.control:
                self.assertIn(c.control, CASES)
        panels = [population(CASES[c], 31, False) for c in ("homo", "low", "diploid", "high")]
        for loci in zip(*panels):
            self.assertEqual(len({x.copies[0] for x in loci}), 1)
            self.assertTrue(set(loci[1].sites) < set(loci[2].sites) < set(loci[3].sites))
        for loci, rate in zip(panels, [0, 0.002, 0.01, 0.02]):
            self.assertAlmostEqual(sum(len(x.sites) for x in loci)/sum(x.length for x in loci),
                                   rate, delta=0.0003)

    def test_same_observations_different_populations(self):
        a = sample("diploid")
        b = sample("twin_pool")
        self.assertNotEqual(a[1][0].copies, b[1][0].copies)
        with TemporaryDirectory() as folder:
            root = Path(folder)
            left = write_reads(fresh(root / "one"), a[2])
            right = write_reads(fresh(root / "two"), b[2])
            self.assertEqual(left, right)
            self.assertEqual((root/"one/r1.fq").read_bytes(), (root/"two/r1.fq").read_bytes())
            self.assertEqual(left, audit(fresh(root / "audit"), a[0], 31, True))
            self.assertEqual(len((root/"audit/origins.tsv").read_text().splitlines()), 2401)
            with self.assertRaises(FileExistsError):
                fresh(root / "two")
        individual, pool = truth(*a)[0], truth(*b)[0]
        self.assertEqual(individual["expressed_pi"], pool["expressed_pi"])
        self.assertEqual(pool["heterozygosity"], 0)
        self.assertEqual(individual["heterozygosity"], 2*individual["expressed_pi"])
        self.assertAlmostEqual(finite_pi([4, 4]), 4/7)
        self.assertAlmostEqual(finite_pi([8, 0]), 0)
        self.assertIsNone(finite_pi([1, 0]))

    def test_controlled_randomness(self):
        _, loci, a = sample("diploid")
        _, _, b = sample("noisy")
        self.assertEqual(a, sample("diploid")[2])
        self.assertNotEqual(a, sample("diploid", 79)[2])
        self.assertLess(max(len(list(g)) for _, g in groupby(a, key=lambda f: f.locus)), 40)
        self.assertTrue(any(x.r1 != y.r1 for x, y in zip(a, b)))
        for x, y in zip(a, b):
            self.assertEqual((x.locus, x.copy, x.start, x.stop, x.sense),
                             (y.locus, y.copy, y.start, y.stop, y.sense))
        self.assertGreater(sum(x.fragments for x in loci if "low" in x.groups), 0)

    def test_full_and_limited_phred_truth_follow_actual_mate_scores(self):
        case, loci, reads = sample("clean")
        # Replace only scores. The ordinary clean model supplies Q45 elsewhere.
        reads[0] = replace(reads[0], q1="#"*2 + "5"*98, q2="$"*100)
        reads[1] = replace(reads[1], q1="?"*100, q2="4"*99 + "?")
        with TemporaryDirectory() as folder:
            write_reads(Path(folder), reads)
            limited = prefix(Path(folder), 512)
        for n, row in [(512, limited), (len(reads), truth(case, loci, reads)[0])]:
            rest = (n-2)*200
            kept = 98*0.01 + 0.001 + rest*10**-4.5
            raw = kept + 2*10**-0.2 + 99*10**-1.9
            self.assertEqual(row["read_bases"], n*200)
            self.assertEqual(row["scored_bases"], rest+200)
            self.assertEqual(row["low_quality_bases"], 101)
            self.assertEqual(row["retained_scored_bases"], rest+99)
            self.assertAlmostEqual(row["phred_expectation"], raw/(rest+200), places=14)
            self.assertAlmostEqual(row["phred_expectation_q20"], kept/(rest+99), places=14)

    def test_dosages_and_actual_broad_spectrum(self):
        for label, expected in [("diploid", "1/2"), ("triploid", "1/3"), ("auto4", "1/4"),
                                ("allo4", "quarters"), ("hexaploid", "1/6"),
                                ("mixed_sixths", "sixths"), ("pool16", "broad_tail"),
                                ("imbalance", "other_single")]:
            case = CASES[label]
            loci = population(case, 31, False)
            maf = [min(population_site(x, p, case)[1].values()) for x in loci for p in x.sites]
            self.assertEqual(shape(maf)[0], expected, label)
            self.assertGreater(len(maf), 300)
        for n in (2, 4, 8, 16):
            case = CASES[f"pool{n}"]
            x = population(case, 31, False)[0]
            self.assertEqual((case.donors, len(x.copies)), (n, 2*n))
        self.assertNotEqual(population(CASES["pool8"], 31, True)[0].weights,
                            population(CASES["uneven_pool"], 31, True)[0].weights)
        x, y = population(CASES["donor_de"], 31, True)[:2]
        self.assertNotEqual(x.weights, y.weights)

    def test_clean_orientation_linkage_and_realized_depth(self):
        case, loci, reads = sample("clean")
        counts, sites, bands, copies = truth(case, loci, reads)
        self.assertEqual(counts["substitution_errors"], 0)
        self.assertGreater(counts["windows"], 0)
        self.assertGreater(counts["beyond_read"], 0)
        self.assertGreater(counts["physically_linked_adjacent"], 0)
        self.assertEqual(sum(r["centers"] for r in bands.values()), counts["bases"])
        self.assertEqual(sum(copies.values()), len(reads))
        self.assertTrue(all(Counter(s["origin_votes"]) == Counter(s["observed_votes"]) for s in sites))
        for f in reads:
            seq = loci[f.locus].copies[f.copy][f.start:f.stop]
            if not f.sense:
                seq = reverse(seq)
            self.assertEqual((f.r1, f.r2), (seq[:100], reverse(seq[-100:])))
        example = sites[3]
        x, p = example["locus"], example["position_1"] - 1
        expected = sum(f.locus == x and (f.start+12 <= p < f.start+88 or
                                        f.stop-88 <= p < f.stop-12) for f in reads)
        self.assertEqual(example["depth"], expected)

    def test_spikes_and_abundance_are_distinct(self):
        high = truth(*sample("abundance"))[0]
        duplicates = truth(*sample("copies"))[0]
        self.assertEqual(high["planted_duplicates"], 0)
        self.assertGreater(duplicates["planted_duplicates"], 600)
        self.assertGreater(duplicates["extra_identical_pairs"], high["extra_identical_pairs"])
        case, loci, reads = sample("adapter")
        expected = sum(r.r1.endswith(ADAPTER) for r in reads)
        self.assertGreater(expected, 0)
        c = truth(case, loci, reads)[0]
        self.assertEqual(expected, c["planted_adapters"])
        self.assertGreaterEqual(c["motif_hits"], expected)

    def test_spliced_isoforms_retain_linked_exons(self):
        a, b = population(CASES["allelic_isoform"], 79, True)[:2]
        self.assertEqual(a.gene, b.gene)
        self.assertGreater(len(b.sites), 1)
        self.assertEqual(b.copies, tuple(seq[:412]+seq[493:] for seq in a.copies))

    def test_technical_controls_have_known_sign_before_assembly(self):
        def counts(name):
            return truth(*sample(name))[0]
        base = counts("diploid")
        for name, metric, direction in [
            ("noisy", "error_rate", 1), ("imbalance", "mean_imbalance", 1),
            ("end_bias", "end_share", 1), ("dynamic", "expression_dynamic_range", 1),
            ("short", "coverage_median", -1), ("long", "coverage_median", 1),
            ("diluted", "coverage_median", -1), ("sense", "sense_fraction", 1),
            ("antisense", "sense_fraction", -1),
        ]:
            self.assertGreater(direction*(counts(name)[metric] - base[metric]), 0, name)
        self.assertGreater(counts("paralog")["shared_fraction"], counts("homo")["shared_fraction"])
        self.assertGreater(counts("repeat")["repeat_fraction"], 0)
        self.assertGreater(counts("isoform")["exon_gap_pairs"], 0)
        self.assertGreater(counts("multiallelic")["multiallelic"], 0)


if __name__ == "__main__":
    unittest.main()
