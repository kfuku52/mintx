#!/usr/bin/env python3
"""Measure partial transcript output and recovery under common output limits.

Use the same full assembly-to-RNA PAF, nuclear transcript IDs (one per line)
and Salmon quant.sf as for the one-to-one comparison. Apply limits to all
records, including unaligned records, before computing new matchings.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from dataclasses import dataclass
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


def read_ranking(path: Path, lengths: dict[str, int]) -> list[str]:
    """Reapply eligibility while ignoring the original base and record limits."""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = ["rank", "transcript", "length", "NumReads", "selected"]
        filtered = reader.fieldnames == [*columns, "eligible"]
        if not filtered and reader.fieldnames not in (
            columns,
            [*columns[:3], "mean_depth", "selected"],
        ):
            raise ValueError("expected a mintx select ranking")
        order = []
        eligible = []
        for rank, row in enumerate(reader, 1):
            name = row["transcript"]
            if int(row["rank"]) != rank or lengths.get(name) != int(row["length"]):
                raise ValueError(f"bad rank or transcript length at rank {rank}")
            order.append(name)
            if filtered and row["eligible"] not in ("true", "false"):
                raise ValueError(f"invalid eligibility at rank {rank}")
            if not filtered or row["eligible"] == "true":
                eligible.append(name)
    if len(order) != len(lengths) or set(order) != lengths.keys():
        raise ValueError("ranking must contain every FASTA ID exactly once")
    return eligible


def limits(
    lengths: dict[str, int], records: int, bases: int, *, ranking: Path | None = None
) -> dict[str, set[str]]:
    """Ranked or longest first. Stop before the first record exceeding the cap."""
    if records < 0 or bases < 0:
        raise ValueError("output limits must be nonnegative")
    order = (
        read_ranking(ranking, lengths)
        if ranking is not None
        else sorted(lengths, key=lengths.get, reverse=True)
    )
    by_bases = set()
    for q in order:
        if lengths[q] > bases:
            break
        bases -= lengths[q]
        by_bases.add(q)
    return {
        "all": set(lengths),
        "at_least_200": {q for q in lengths if lengths[q] >= 200},
        "by_records": set(order[:records]),
        "by_bases": by_bases,
    }


def covered_bases(intervals: list[tuple[int, int]]) -> int:
    covered = end = 0
    for left, right in sorted(intervals):
        covered += max(0, right - max(left, end))
        end = max(end, right)
    return covered


@dataclass
class TranscriptHits:
    """Reference evidence kept separate from candidate selection."""

    graph: dict[str, set[str]]
    stringent: dict[str, set[str]]
    spans: dict[str, list[tuple[str, int, int]]]
    sizes: dict[str, int]
    partial: set[str]
    non_nuclear: set[str]

    def union90(self, keep: set[str]) -> int:
        return sum(
            covered_bases([(a, b) for q, a, b in xs if q in keep]) * 10
            >= 9 * self.sizes[t]
            for t, xs in self.spans.items()
        )

    def matched(self, keep: set[str], *, stringent: bool = False) -> int:
        graph = self.stringent if stringent else self.graph
        return matching_size({q: ts for q, ts in graph.items() if q in keep})


def collect_hits(
    lengths: dict[str, int],
    paf: Path,
    nuclear: set[str],
    eligible: set[str],
) -> TranscriptHits:
    if not eligible <= nuclear:
        raise ValueError("eligible transcripts must be nuclear")
    graph = defaultdict(set)
    stringent = defaultdict(set)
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
        spans[t].append((q, hit["tstart"], hit["tend"]))
        sizes[t] = hit["tlen"]
        if hit["tend"] - hit["tstart"] >= 0.90 * sizes[t]:
            graph[q].add(t)

            if (
                hit["qend"] - hit["qstart"] >= 0.95 * lengths[q]
                and hit["tend"] - hit["tstart"] >= 0.95 * sizes[t]
            ):
                stringent[q].add(t)
    return TranscriptHits(
        graph,
        stringent,
        spans,
        sizes,
        explained - graph.keys(),
        other_hits - nuclear_hits,
    )


def analyze(
    lengths: dict[str, int],
    paf: Path,
    nuclear: set[str],
    eligible: set[str],
    records: int,
    bases: int,
    *,
    ranking: Path | None = None,
) -> dict:
    hits = collect_hits(lengths, paf, nuclear, eligible)
    subsets = limits(lengths, records, bases, ranking=ranking)
    subsets["without_non_nuclear"] = subsets["all"] - hits.non_nuclear
    output = {}
    for name, keep in subsets.items():
        n = hits.matched(keep)
        output[name] = {
            "records": len(keep),
            "bases": sum(lengths[q] for q in keep),
            "one_to_one": n,
            "f1": 200 * n / (len(eligible) + len(keep)) if eligible else None,
        }
    return {
        "eligible": len(eligible),
        "partial": len(hits.partial),
        "union_recovered": hits.union90(subsets["all"]),
        "subsets": output,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("assembly", "paf", "nuclear", "quant"):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument(
        "--ranking",
        type=Path,
        help="Full mintx select ranking TSV (default: longest first)",
    )
    parser.add_argument("--records", type=int, required=True)
    parser.add_argument("--bases", type=int, required=True)
    args = parser.parse_args()
    ids = set(args.nuclear.read_text().split())
    result = analyze(
        lengths_of(args.assembly),
        args.paf,
        ids,
        ev.read_expressed_transcripts(args.quant) & ids,
        args.records,
        args.bases,
        ranking=args.ranking,
    )
    print(json.dumps(result, indent=2))
