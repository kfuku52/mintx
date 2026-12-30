"""Summarize parental SNP consistency on localized primary minimap2 --cs=short PAF."""

import argparse
from collections import Counter
from itertools import pairwise
import json
from pathlib import Path

if __package__:
    from .diversity_io import digest, fraction, paired_fasta, read_fasta, require
    from .diversity_paf import project, select
    from .diversity_snps import markers
else:
    from diversity_io import digest, fraction, paired_fasta, read_fasta, require
    from diversity_paf import project, select
    from diversity_snps import markers


def parent(alleles, base):
    if base == alleles[0]:
        return "ref"
    if base == alleles[1]:
        return "alt"
    return None


class Summary:
    def __init__(self):
        self.alleles = set()
        self.counts = Counter(dict.fromkeys("""
            records zero_calls single_call informative mixed mixed_two_each
            projected ref alt third_alleles unknown parent_calls
            pairs inconsistent_pairs four_marker_windows four_marker_records
            supported_pairs supported_records
            supported_inconsistent_pairs supported_mixed
        """.split(), 0))

    def observe(self, chrom, sites, column):
        c = self.counts
        c["records"] += 1
        calls = []
        for site in sites:
            pos, alleles, base = site[0], site[1], site[column]
            label = parent(alleles, base)
            c["projected"] += 1
            c[label or ("unknown" if base == "N" else "third_alleles")] += 1
            if label:
                self.alleles.add((chrom, pos, label))
                calls.append(label)
        n = len(calls)
        c["parent_calls"] += n
        c["zero_calls" if n == 0 else "single_call" if n == 1 else "informative"] += 1
        minor = min(calls.count("ref"), calls.count("alt"))
        c["mixed"] += minor > 0
        c["mixed_two_each"] += minor >= 2
        c["pairs"] += max(0, n - 1)
        c["inconsistent_pairs"] += sum(x != y for x, y in pairwise(calls))
        c["four_marker_records"] += n >= 4
        supported = supported_mixed = False
        for i in range(2, n - 1):
            a, b, d, e = calls[i-2:i+2]
            c["four_marker_windows"] += 1
            if a == b and d == e:
                supported = True
                c["supported_pairs"] += 1
                c["supported_inconsistent_pairs"] += b != d
                supported_mixed |= b != d
        c["supported_records"] += supported
        c["supported_mixed"] += supported_mixed

    def report(self):
        c = self.counts
        loci = {(chrom, pos) for chrom, pos, _ in self.alleles}
        return dict(c, unique_parental_alleles=len(self.alleles), unique_parental_sites=len(loci),
                    sites_both_parents=len(self.alleles) - len(loci),
                    parental_sites_by_chromosome=dict(Counter(chrom for chrom, _ in loci)),
                    occupied_10kb_bins=len({(chrom, pos // 10000) for chrom, pos in loci}),
                    mixed_fraction=fraction(c["mixed"], c["informative"]),
                    supported_mixed_fraction=fraction(c["supported_mixed"], c["supported_records"]),
                    inconsistency=fraction(c["inconsistent_pairs"], c["pairs"]),
                    supported_inconsistency=fraction(c["supported_inconsistent_pairs"],
                                                      c["supported_pairs"]))


def compare(counts, sites):
    """Keep the same consecutive projected columns, even if an allele is lost."""
    pairs = [(parent(ab, before), parent(ab, after)) for _, ab, before, after in sites]
    counts["zero_projected_records"] += not pairs
    counts["zero_common_parental_calls"] += not any(a and b for a, b in pairs)
    for old, new in pairs:
        counts["lost_calls"] += bool(old) and not new
        counts["gained_calls"] += bool(new) and not old
        counts["parent_changes"] += old is not None and new is not None and old != new
        counts["both_no_call"] += not old and not new
    compared = 0
    for (a, x), (b, y) in pairwise(pairs):
        counts["projected_pairs"] += 1
        if a and b and x and y:
            compared += 1
            counts["made_concordant"] += a != b and x == y
            counts["made_discordant"] += a == b and x != y
            counts["kept_concordant"] += a == b and x == y
            counts["kept_discordant"] += a != b and x != y
        elif a and b:
            counts["lost_pairs"] += 1
        elif x and y:
            counts["gained_pairs"] += 1
        else:
            counts["neither_callable_pairs"] += 1
    counts["pairs_compared"] += compared
    counts["zero_comparable_pairs_records"] += compared == 0


def evaluate(paf, marker_file, *, syri=False, assembly=None, changed=None):
    require((assembly is None) == (changed is None), "provide --assembly and --changed together")
    positions, alleles, snps = markers(marker_file, syri)
    primary = alternate = None
    paths = {"paf": paf, "syri" if syri else "markers": marker_file}
    if assembly is not None:
        primary = read_fasta(assembly)
        alternate = paired_fasta(primary, read_fasta(changed))
        paths.update(assembly=assembly, changed=changed)
    original, alternative = Summary(), Summary()
    paired = Counter(dict.fromkeys("""
        zero_projected_records zero_common_parental_calls zero_comparable_pairs_records
        gained_calls lost_calls parent_changes both_no_call projected_pairs pairs_compared
        made_concordant made_discordant kept_concordant kept_discordant
        gained_pairs lost_pairs neither_callable_pairs
    """.split(), 0))
    filters, covered = {}, set()
    for a in select(paf, primary, positions, filters):
        sites = list(project(a, positions.get(a.chrom, []), alleles.get(a.chrom, {}),
                             primary, alternate))
        covered.update((a.chrom, s[0]) for s in sites)
        original.observe(a.chrom, sites, 2)
        if alternate is not None:
            alternative.observe(a.chrom, sites, 3)
            compare(paired, sites)
    result = dict(sha256={name: digest(path) for name, path in paths.items()},
                  markers=snps, filters=filters, covered_sites=len(covered),
                  fraction_sites_covered=fraction(len(covered), snps["unique_sites"]),
                  original=original.report())
    if alternate is not None:
        paired["gained_unique_parental_alleles"] = len(alternative.alleles - original.alleles)
        paired["lost_unique_parental_alleles"] = len(original.alleles - alternative.alleles)
        paired["no_call_pairs"] = paired["projected_pairs"] - paired["pairs_compared"]
        paired["records_compared"] = filters["localized"] - paired["zero_comparable_pairs_records"]
        old = paired["made_concordant"] + paired["kept_discordant"]
        new = paired["made_discordant"] + paired["kept_discordant"]
        paired["original_inconsistency"] = fraction(old, paired["pairs_compared"])
        paired["changed_inconsistency"] = fraction(new, paired["pairs_compared"])
        result.update(changed=alternative.report(), paired=dict(paired))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--paf", required=True, type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--syri", type=Path, help="SyRI .out or .out.gz")
    group.add_argument("--markers", type=Path, help="TSV chrom, pos (1-based), ref, alt")
    parser.add_argument("--assembly", type=Path, help="original FASTA used for the PAF")
    parser.add_argument("--changed", type=Path, help="same records, optional .phased suffix")
    args = parser.parse_args()
    result = evaluate(args.paf, args.syri or args.markers, syri=bool(args.syri),
                      assembly=args.assembly, changed=args.changed)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
