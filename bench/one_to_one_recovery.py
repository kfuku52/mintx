#!/usr/bin/env python3
"""Check how many recovered transcripts have distinct assembly records.

Use the assembly-to-cDNA PAF from the RNA benchmark. Include secondary
alignments and count each query ID and each target ID at most once in the
maximum matching. The ordinary recovery count may reuse query IDs.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import defaultdict, deque
from pathlib import Path

if __package__:
    from . import evaluate_real_rnaseq_assemblies as evaluate
else:
    import evaluate_real_rnaseq_assemblies as evaluate


def matching_size(graph: dict[str, set[str]]) -> int:
    """Maximum cardinality by alternating paths, without recursive search."""
    by_query: dict[str, str] = {}
    by_target: dict[str, str] = {}

    def augment(start: str) -> None:
        queue = deque([start])
        parent: dict[str, str] = {}
        while queue:
            query = queue.popleft()
            for target in graph[query]:
                if target in parent:
                    continue
                parent[target] = query
                if target in by_target:
                    queue.append(by_target[target])
                    continue
                # Flip the assignments back from this unused target.
                while True:
                    query = parent[target]
                    old = by_query.get(query)
                    by_query[query] = target
                    by_target[target] = query
                    if old is None:
                        return
                    target = old

    # Each new query can increase the current maximum by at most one.
    for start in graph:
        augment(start)
    return len(by_query)


def sampled_transcripts(path: Path) -> set[str]:
    sampled = set()
    for name, header, _ in evaluate.read_fasta(path):
        match = re.search(r"(?:^|\s)fragment_count=(\d+)(?:\s|$)", header)
        if not match:
            raise ValueError(f"missing fragment_count for {name} in {path}")
        if int(match[1]) > 0:
            sampled.add(name)
    return sampled


def summarize(paf: Path, eligible: set[str]) -> dict:
    graphs = {cutoff: defaultdict(set) for cutoff in (90, 95)}
    for hit in evaluate.parse_paf(paf):
        target = str(hit["target"])
        if target not in eligible or float(hit["identity"]) < 0.95 or int(hit["block"]) < 100:
            continue
        query_cov = (int(hit["qend"]) - int(hit["qstart"])) / int(hit["qlen"])
        target_cov = (int(hit["tend"]) - int(hit["tstart"])) / int(hit["tlen"])
        for cutoff, graph in graphs.items():
            if min(query_cov, target_cov) >= cutoff / 100:
                graph[str(hit["query"])].add(target)
    result: dict[str, int | dict[str, int]] = {"eligible_targets": len(eligible)}
    for cutoff, graph in graphs.items():
        result[f"bi{cutoff}"] = {
            "queries": len(graph),
            "targets": len({t for targets in graph.values() for t in targets}),
            "one_to_one": matching_size(graph),
        }
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--salmon-quant", type=Path, help="quant.sf, selecting TPM >= 1")
    group.add_argument("--simulation-truth", type=Path, help="MinTx *.transcripts.fa")
    args = parser.parse_args()
    if args.salmon_quant is not None:
        if not args.salmon_quant.is_file():
            parser.error(f"missing quantification file {args.salmon_quant}")
        eligible = evaluate.read_expressed_transcripts(args.salmon_quant)
    else:
        eligible = sampled_transcripts(args.simulation_truth)
    print(json.dumps(summarize(args.paf, eligible), indent=2))


if __name__ == "__main__":
    main()
