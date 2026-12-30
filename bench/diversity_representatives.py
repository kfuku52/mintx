#!/usr/bin/env python3
"""Try alternative representatives from a fixed short-read MinTx assembly."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

if __package__:
    from .diversity_io import differences, fresh, paired_fasta, read_fasta, require, reverse
    from .protein_redundancy import read_map
else:
    from diversity_io import differences, fresh, paired_fasta, read_fasta, require, reverse
    from protein_redundancy import read_map


def comparable(original, candidate):
    """Accept a near-full ungapped match on a sampled 19-mer diagonal."""
    n = len(original)
    if original == candidate or not 98*n <= 100*len(candidate) <= 102*n:
        return False
    for seq in (candidate, reverse(candidate)):
        # A missed seed or repeat can leave the original in place.
        offsets = set()
        for i in range(n // 10, n - 19, max(16, n // 8)):
            j = seq.find(original[i:i+19])
            if j >= 0:
                offsets.add(j - i)
        for shift in offsets:
            start = max(0, -shift)
            end = min(n, len(seq) - shift)
            span = end - start
            if 100*span < 98*max(n, len(seq)):
                continue
            errors = differences(original[start:end], seq[start+shift:end+shift])
            if 100*errors <= 2*span:
                return True
    return False


def choose(primary, phased, catalog):
    """Return one original transcript ID per group, in baseline representative order."""
    require(primary.keys() == catalog.keys(), "assembly and map IDs differ")
    groups = defaultdict(list)
    for name, seq in primary.items():
        rep, length, _ = catalog[name]
        require(length == len(seq), f"map length differs for {name}")
        groups[rep].append(name)

    winners = {}
    for rep, seq in primary.items():
        if rep not in groups:
            continue
        best = rep
        if seq != phased[rep]:
            # Keep ORF rank. Then minimize the length change, prefer longer
            # sequences on ties, and use the original FASTA order as the last tie.
            peers = (t for t in groups[rep]
                     if catalog[t][2] == catalog[rep][2] and primary[t] == phased[t]
                     and comparable(seq, primary[t]))
            best = min(peers, key=lambda t: (abs(len(primary[t]) - len(seq)), -len(primary[t])),
                       default=rep)
        winners[rep] = best
    return winners


def run(assembly, phased, representative_map, out):
    primary = read_fasta(assembly)
    other = paired_fasta(primary, read_fasta(phased), product=True)
    catalog = read_map(representative_map)
    winners = choose(primary, other, catalog)
    dest = fresh(out)
    with (dest / "selected.fa").open("x", encoding="utf-8") as fasta, \
            (dest / "choices.tsv").open("x", encoding="utf-8", newline="") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow(("representative", "selected", "orf_aa", "representative_edits",
                         "representative_length", "selected_length"))
        for rep, name in winners.items():
            seq = primary[name]
            print(f">{name} len={len(seq)}", file=fasta)
            for start in range(0, len(seq), 80):
                print(seq[start:start+80], file=fasta)
            edits = differences(primary[rep], other[rep]) if primary[rep] != other[rep] else 0
            writer.writerow((rep, name, catalog[rep][2], edits, len(primary[rep]), len(seq)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True, help="full primary FASTA")
    parser.add_argument("--phased", type=Path, required=True, help="matching --phased-out FASTA")
    parser.add_argument("--representative-map", type=Path, required=True, help="plain MinTx TSV")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    try:
        run(args.assembly, args.phased, args.representative_map, args.out)
    except (ValueError, OSError, EOFError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
