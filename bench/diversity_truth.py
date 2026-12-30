"""Independent population and finite-sample targets in source transcript coordinates."""

from collections import Counter
from itertools import pairwise
import math
import statistics

if __package__:
    from .diversity_io import fraction, require, reverse
    from .diversity_observations import Observations
else:
    from diversity_io import fraction, require, reverse
    from diversity_observations import Observations


BANDS = ("lt_8", "8_19", "20_49", "ge_50")
MODES = {"1/2": (0.5,), "1/3": (1/3,), "1/4": (0.25,), "1/6": (1/6,),
         "quarters": (1/4, 1/2), "sixths": (1/6, 1/3, 1/2)}


def quantile(values, p):
    return sorted(values)[math.ceil(len(values) * p / 100) - 1] if values else None


def shape(mafs):
    """Classify actual expressed probabilities, never donor counts or fitted calls."""
    rounded = Counter(round(m, 9) for m in mafs)
    if not rounded:
        return "no_biallelic_sites", None
    for label, modes in MODES.items():
        if set(rounded) == {round(m, 9) for m in modes}:
            if all(abs(n/len(mafs) - 1/len(modes)) <= 0.05 for n in rounded.values()):
                return label, False
    if len(rounded) == 1:
        return "other_single", False
    bands = Counter(min(4, int(round(m*10, 9))) for m in mafs)
    if len(bands) >= 3 and sum(m < 0.2 for m in rounded.elements()) * 10 >= len(mafs):
        return "broad_tail", True
    return "other_mixture", None


def catalog_truth(loci):
    """Use each distinct expressed sequence once per locus. Retain every 25-mer."""
    within = total = related = gap = 0
    by_word = Counter()
    for x in loci:
        k = len(x.haplotypes)
        related += k * (k - 1) // 2
        if x.index % 2 and ("paralog" in x.groups or "isoform" in x.groups):
            between = k * len(loci[x.index-1].haplotypes)
            related += between
            if "isoform" in x.groups:
                gap += between
        for seq in x.haplotypes:
            counts = Counter(min(word, reverse(word))
                             for i in range(len(seq) - 24) for word in [seq[i:i+25]])
            total += sum(counts.values())
            within += sum(n for n in counts.values() if n > 1)
            by_word.update(counts.keys())
    shared = 0
    for x in loci:
        for seq in x.haplotypes:
            for i in range(len(seq) - 24):
                word = seq[i:i+25]
                shared += by_word[min(word, reverse(word))] > 1
    return dict(word_positions=total, repeated_positions=within, shared_positions=shared,
                repeat_fraction=within/total, shared_fraction=shared/total,
                related_pairs=related, exon_gap_pairs=gap, gap_fraction=fraction(gap, related))


def local_counts(locus):
    # All intact 31-base interiors with at least two true variable positions.
    starts = set()
    for a, b in pairwise(locus.sites):
        starts.update(range(max(12, b-30), min(a+1, locus.length-42)))
    return [len({seq[i:i+31] for seq in locus.haplotypes}) for i in starts]


def population_site(x, pos, case):
    sequence = "".join(s[pos] for s in x.copies)
    h = case.ploidy
    het = sum(len(set(sequence[j:j+h])) > 1 for j in range(0, len(sequence), h))
    frequencies = {base: math.fsum(w for b, w in zip(sequence, x.weights) if b == base)
                   for base in sorted(set(sequence))}
    pi = math.fsum(p * (1-p) for p in frequencies.values())
    return het, frequencies, pi


def finite_pi(counts):
    n = sum(counts)
    return fraction(sum(c * (n-c) for c in counts), n * (n-1))


def truth(case, loci, fragments):
    """Return a wide library row, SNP rows, depth strata, and origin-copy counts."""
    obs = Observations(loci, fragments)
    depths, expression, ends, mafs, windows, sites = [], [], [], [], [], []
    strata = {b: dict(centers=0, votes=0, variable=0, biallelic=0, sum_pi=0.0,
                      sampled_biallelic=0, maf_bins=[0]*10, sampled_maf_bins=[0]*10,
                      finite_sites=0, finite_pi_sum=0.0) for b in BANDS}
    heterozygous = multi = deep = tail = adjacent = long = linked = replicated = 0
    for x in loci:
        require(len(x.copies) == case.donors * case.ploidy, "incomplete population")
        rows = obs.depths[x.index]
        d = list(map(sum, zip(*rows)))
        q = len(d) // 4
        five, three = sum(d[:q]), sum(d[-q:])
        if five + three:
            ends.append(three/(five+three))
        expression.extend(sum(r)/x.length for r in rows if sum(r))
        windows.extend(local_counts(x))
        depths.extend(d)
        positions = set(x.sites)
        prev = None
        for pos, depth in enumerate(d):
            band = BANDS[(depth >= 8) + (depth >= 20) + (depth >= 50)]
            s = strata[band]
            s["centers"] += 1
            s["votes"] += depth
            s["finite_sites"] += depth >= 2
            if pos not in positions:
                continue
            het, frequencies, pi = population_site(x, pos, case)
            heterozygous += het
            s["variable"] += 1
            s["sum_pi"] += pi
            clean = Counter()
            for seq, row in zip(x.haplotypes, rows):
                clean[seq[pos]] += row[pos]
            sampled_pi = finite_pi(clean.values())
            s["finite_pi_sum"] += sampled_pi or 0
            if len(frequencies) == 2:
                replicated += min(obs.first[x.index, pos][b] for b in frequencies) >= 2
                maf = round(min(frequencies.values()), 12)
                mafs.append(maf)
                s["biallelic"] += 1
                s["maf_bins"][min(9, int(20*maf))] += 1
                if min(clean.values()) > 0:
                    s["sampled_biallelic"] += 1
                    s["sampled_maf_bins"][min(9, 20*min(clean.values())//depth)] += 1
                if depth >= 50:
                    deep += 1
                    tail += maf < 0.20
            else:
                multi += 1
            observed = obs.bases[x.index, pos]
            coobserved = obs.links[x.index, pos]
            require(sum(observed.values()) == depth, "inconsistent SNP depth")
            if prev is not None:
                adjacent += 1
                long += pos - prev >= case.read_length
                linked += coobserved > 0
            sites.append(dict(locus=x.index, position_1=pos+1, heterozygous_donors=het,
                              frequencies=frequencies, pi=pi, depth=depth,
                              origin_votes=dict(clean), observed_votes=dict(observed),
                              first_origin_votes=dict(obs.first[x.index, pos]),
                              finite_pi=sampled_pi, distance=None if prev is None else pos-prev,
                              linked_fragments=coobserved))
            prev = pos

    for row in strata.values():
        row["population_pi"] = fraction(row["sum_pi"], row["centers"])
        row["finite_pi"] = fraction(row["finite_pi_sum"], row["finite_sites"])
    bases, biallelic, variable = len(depths), len(mafs), len(sites)
    require(biallelic + multi == variable, "missing truth SNPs")
    high = [d for d in depths if d >= 8]
    pi_sum = math.fsum(r["pi"] for r in sites)
    e10, e90 = quantile(expression, 10), quantile(expression, 90)
    more = sum(n > 2 for n in windows)
    pattern, heterogeneous = shape(mafs)
    counts = dict(libraries=1, donors=case.donors, ploidy=case.ploidy, loci=len(loci),
                  genes=len({x.gene for x in loci}), haplotypes=sum(len(x.haplotypes) for x in loci),
                  nominal_variation=case.variation, bases=bases, donor_bases=bases*case.donors,
                  heterozygous_donor_sites=heterozygous, heterozygosity=heterozygous/(bases*case.donors),
                  variable=variable, biallelic=biallelic, multiallelic=multi, pi_sum=pi_sum,
                  expressed_pi=pi_sum/bases, biallelic_fraction=biallelic/bases,
                  snp_density=1000*variable/bases, multiallelic_fraction=fraction(multi, variable),
                  adjacent=adjacent, beyond_read=long, physically_linked_adjacent=linked,
                  windows=len(windows), haplotype_sum=sum(windows), more_than_two=more,
                  mean_haplotypes=fraction(sum(windows), len(windows)),
                  replicated_sites=replicated, replicated_fraction=fraction(replicated, biallelic),
                  more_than_two_fraction=fraction(more, len(windows)),
                  deep_biallelic=deep, deep_low_maf=tail, low_maf_fraction=fraction(tail, deep),
                  mean_imbalance=fraction(math.fsum(0.5-p for p in mafs), biallelic),
                  maf_variance=statistics.pvariance(mafs) if mafs else None,
                  maf_distribution=dict(sorted(Counter(f"{p:.9f}" for p in mafs).items())),
                  shape=pattern, heterogeneous_reference=heterogeneous,
                  depth_ge_8=len(high), depth_ge_8_fraction=len(high)/bases,
                  positive_haplotypes=len(expression), expression_depth_p10=e10,
                  expression_depth_p90=e90, expression_dynamic_range=e90/e10,
                  end_loci=len(ends), end_share=fraction(sum(ends), len(ends)))
    for band, row in strata.items():
        counts["centers_" + band] = row["centers"]
        counts["pi_" + band] = row["population_pi"]
    for p, suffix in [(10, "p10"), (50, "median"), (90, "p90")]:
        for name, series in [("coverage", depths), ("callable_coverage", high), ("maf", mafs)]:
            counts[f"{name}_{suffix}"] = quantile(series, p)
    return counts | obs.counts | catalog_truth(loci), sites, strata, obs.copies
