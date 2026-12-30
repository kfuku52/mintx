"""Physical coverage, errors and SNP observations using known fragment origins."""

from collections import Counter, defaultdict
from itertools import accumulate
import math

if __package__:
    from .diversity_io import differences, fraction, require
    from .diversity_reads import ADAPTER
else:
    from diversity_io import differences, fraction, require
    from diversity_reads import ADAPTER


def motif(read):
    return any(word in read or read.endswith((word[:10], word[:11], word[:12]))
               for word in (ADAPTER, "CTGTCTCTTATAC"))


def quality_counts(qualities, total):
    """Recount both expectations from complete FASTQ score strings and their multiplicities."""
    counts = Counter()
    unscored = 0
    for quality, copies in qualities.items():
        if quality and quality[0] in "$?" and quality == quality[0] * len(quality):
            unscored += copies * len(quality)  # Constant Q3 or Q30 read.
            continue
        for char in quality:
            counts[ord(char) - 33] += copies
    scored = sum(counts.values())
    require(scored + unscored == total and all(0 <= q <= 93 for q in counts),
            "invalid Phred scores or base count mismatch")
    retained = sum(n for q, n in counts.items() if q >= 20)
    raw = math.fsum(n * 10**(-q/10) for q, n in counts.items())
    kept = math.fsum(n * 10**(-q/10) for q, n in counts.items() if q >= 20)
    return dict(phred_expectation=fraction(raw, scored), low_quality_bases=scored-retained,
                scored_bases=scored, retained_scored_bases=retained,
                phred_expectation_q20=min(0.01, kept/retained) if retained else None)


class Observations:
    """One depth vote per sequenced center with physical 12-base flanks.

    No k-mer collapse, hash thinning, masking, allele cutoff or consensus repair.
    Count overlap disagreements separately instead of assigning them to a parent.
    """

    def __init__(self, loci, fragments):
        self.copies = Counter()
        self.bases = defaultdict(Counter)
        self.first = defaultdict(Counter)
        self.links = Counter()
        self.depths = {x.index: [[0] * (x.length + 1) for _ in x.haplotypes] for x in loci}
        strands, qualities = Counter(), Counter()
        total = biological = spikes = hits = errors = overlaps = disagreements = 0
        seen = set()
        for f in fragments:
            x = loci[f.locus]
            src = x.copies[f.copy]
            self.copies[(x.index, f.copy)] += 1
            strands[x.index] += f.sense
            first_copy = (f.r1, f.r2) not in seen
            seen.add((f.r1, f.r2))
            total += len(f.r1) + len(f.r2)
            spikes += f.adapter
            hits += motif(f.r1) or motif(f.r2)
            qualities[f.q1] += 1
            qualities[f.q2] += 1
            (a, left), (b, right) = f.intervals()
            biological += len(left) + len(right)
            errors += differences(left, src[a:a+len(left)]) + differences(right, src[b:b+len(right)])
            lo, hi = a + 12, a + len(left) - 12
            start, end = b + 12, b + len(right) - 12
            if start < hi:
                overlaps += hi - start
                disagreements += differences(left[start-a:hi-a], right[start-b:hi-b])
            # Difference arrays accumulate the union of both mate spans.
            delta = self.depths[x.index][x.haplotypes.index(src)]
            delta[lo] += 1
            delta[hi] -= 1
            delta[max(start, hi)] += 1
            delta[end] -= 1
            previous = False
            for pos in x.sites:
                first, second = lo <= pos < hi, start <= pos < end
                if first or second:
                    base = left[pos-a] if first else right[pos-b]
                    if first and second and base != right[pos-b]:
                        base = "?"
                    self.bases[x.index, pos][base] += 1
                    if first_copy:
                        self.first[x.index, pos][src[pos]] += 1
                    if previous:
                        self.links[x.index, pos] += 1
                previous = first or second
        sense = sum(strands.values())
        n = len(fragments)
        require(sum(x.fragments for x in loci) == n, "fragment budget mismatch")
        for x in loci:
            require(sum(self.copies[x.index, i] for i in range(len(x.copies))) == x.fragments,
                    "locus fragment count mismatch")
            self.depths[x.index] = [list(accumulate(delta[:-1])) for delta in self.depths[x.index]]
        self.counts = dict(fragments=n, read_bases=total, biological_bases=biological,
                           substitution_errors=errors, error_rate=errors/biological,
                           **quality_counts(qualities, total),
                           overlap_centers=overlaps, disagreements=disagreements,
                           disagreement_rate=fraction(disagreements, overlaps),
                           sense_fragments=sense, sense_fraction=sense/n,
                           mean_skew=sum(abs(2*strands[x.index]/x.fragments - 1)
                                         for x in loci) / len(loci),
                           planted_adapters=spikes, adapter_spike_fraction=spikes/n,
                           motif_hits=hits, motif_fraction=hits/n,
                           planted_duplicates=sum(f.duplicate for f in fragments),
                           extra_identical_pairs=n-len(seen), duplicate_fraction=1-len(seen)/n)
