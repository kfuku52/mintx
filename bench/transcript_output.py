#!/usr/bin/env python3
"""Measure partial transcript output and recovery under common output limits.

Use the same full assembly-to-RNA PAF, nuclear transcript IDs (one per line)
and Salmon quant.sf as for the one-to-one comparison. Apply limits to all
records, including unaligned records, before computing new matchings.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

if __package__:
    from . import evaluate_real_rnaseq_assemblies as ev
    from .one_to_one_recovery import matching_size
else:
    import evaluate_real_rnaseq_assemblies as ev
    from one_to_one_recovery import matching_size


def lengths_of(assembly: Path) -> dict[str, int]:
    lengths = {}
    for query, _, sequence in ev.read_fasta(assembly):
        if query in lengths or not sequence:
            raise ValueError(f"duplicate or empty sequence {query} in {assembly}")
        lengths[query] = len(sequence)
    return lengths


def limits(lengths: dict[str, int], records: int, bases: int) -> dict[str, set[str]]:
    """Longest first, stable ties. Stop before the first record exceeding the cap."""
    if records < 0 or bases < 0:
        raise ValueError("output limits must be nonnegative")
    order = sorted(lengths, key=lengths.get, reverse=True)
    by_bases = set()
    for q in order:
        if lengths[q] > bases:
            break
        bases -= lengths[q]
        by_bases.add(q)
    return {
        "all": set(order),
        "at_least_200": {q for q in order if lengths[q] >= 200},
        "by_records": set(order[:records]),
        "by_bases": by_bases,
    }


def covered_bases(intervals: list[tuple[int, int]]) -> int:
    covered = end = 0
    for left, right in sorted(intervals):
        covered += max(0, right - max(left, end))
        end = max(end, right)
    return covered


def analyze(
    lengths: dict[str, int],
    paf: Path,
    nuclear: set[str],
    eligible: set[str],
    records: int,
    bases: int,
) -> dict:
    if not eligible <= nuclear:
        raise ValueError("eligible transcripts must be nuclear")
    graph = defaultdict(set)
    spans = defaultdict(list)
    sizes = {}
    nuclear_hits, other_hits, explained = set(), set(), set()
    for hit in ev.parse_paf(paf):
        q, t = hit["query"], hit["target"]
        if lengths.get(q) != hit["qlen"]:
            raise ValueError(f"PAF and FASTA disagree for {q}")
        if hit["identity"] < 0.95 or hit["block"] < 100:
            continue
        if hit["qend"] - hit["qstart"] < 0.90 * lengths[q]:
            continue
        # Exclude a non-nuclear query only if no nuclear RNA (even one
        # below the expression threshold) also explains its sequence.
        if t not in nuclear:
            other_hits.add(q)
            continue
        nuclear_hits.add(q)
        if t not in eligible:
            continue
        explained.add(q)
        spans[t].append((hit["tstart"], hit["tend"]))
        sizes[t] = hit["tlen"]
        if hit["tend"] - hit["tstart"] >= 0.90 * sizes[t]:
            graph[q].add(t)

    subsets = limits(lengths, records, bases)
    subsets["without_non_nuclear"] = subsets["all"] - (other_hits - nuclear_hits)
    output = {}
    for name, keep in subsets.items():
        n = matching_size({q: ts for q, ts in graph.items() if q in keep})
        output[name] = dict(
            records=len(keep),
            bases=sum(lengths[q] for q in keep),
            one_to_one=n,
            f1=200 * n / (len(eligible) + len(keep)) if eligible else None,
        )
    return dict(
        eligible=len(eligible),
        partial=len(explained - graph.keys()),
        union_recovered=sum(covered_bases(xs) * 10 >= 9 * sizes[t] for t, xs in spans.items()),
        subsets=output,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("assembly", "paf", "nuclear", "quant"):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument("--records", type=int, required=True)
    parser.add_argument("--bases", type=int, required=True)
    args = parser.parse_args()
    ids = set(args.nuclear.read_text().split())
    result = analyze(
        lengths_of(args.assembly), args.paf, ids, ev.read_expressed_transcripts(args.quant) & ids,
        args.records, args.bases,
    )
    print(json.dumps(result, indent=2))
