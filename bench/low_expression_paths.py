#!/usr/bin/env python3
"""Audit low-expression recovery in assembly-to-cDNA PAFs with secondary hits.

The optional extra PAF must contain only additional records, e.g. filtered
transcripts or deduplicated alternative walks. Query IDs are local to each file.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

if __package__:
    from . import exact_graph_paths
    from .evaluate_real_rnaseq_assemblies import parse_paf
    from .one_to_one_recovery import matching_size
else:
    import exact_graph_paths
    from evaluate_real_rnaseq_assemblies import parse_paf
    from one_to_one_recovery import matching_size


def expression_groups(quant: Path, eligible_ids: Path | None = None) -> tuple[set[str], set[str]]:
    allowed = set(eligible_ids.read_text().splitlines()) if eligible_ids else None
    expressed, low, seen = set(), set(), set()
    with quant.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not {"Name", "TPM"}.issubset(rows.fieldnames or ()):
            raise ValueError(f"{quant} requires Name and TPM columns")
        for row in rows:
            name = row["Name"]
            tpm = float(row["TPM"] or "nan")
            if not name or name in seen or not math.isfinite(tpm) or tpm < 0:
                raise ValueError(f"invalid or duplicate transcript at {quant}:{rows.line_num}")
            seen.add(name)
            if tpm >= 1 and (allowed is None or name in allowed):
                expressed.add(name)
                if tpm < 5:
                    low.add(name)
    return expressed, low


def covered90(intervals: list[tuple[int, int, int]]) -> bool:
    """Union of half-open reference spans, including overlapping fragment hits."""
    covered = end = 0
    length = intervals[0][2]
    for left, right, size in sorted(intervals):
        if size != length or not 0 <= left < right <= length:
            raise ValueError("inconsistent target spans")
        covered += max(0, right - max(left, end))
        end = max(end, right)
    return covered * 10 >= length * 9


def summarize(
    paf: Path,
    expressed: set[str],
    low: set[str],
    extra_paf: Path | None = None,
    *,
    graph_inputs: tuple[Path, Path, Path, int] | None = None,
    path_usage: bool = False,
) -> dict:
    if path_usage and graph_inputs is None:
        raise ValueError("path usage requires exact graph search")
    graph = defaultdict(set)
    spans = defaultdict(list)

    def add_hits(path: Path, prefix: str) -> None:
        for hit in parse_paf(path):
            target = str(hit["target"])
            if target not in expressed or hit["block"] < 100 or hit["identity"] < 0.95:
                continue
            left, right, size = int(hit["tstart"]), int(hit["tend"]), int(hit["tlen"])
            if target in low:
                spans[target].append((left, right, size))
            query_span = int(hit["qend"]) - int(hit["qstart"])
            if query_span * 10 >= 9 * int(hit["qlen"]) and (right - left) * 10 >= 9 * size:
                graph[prefix + str(hit["query"])].add(target)

    def restrict(ids: set[str]) -> dict[str, set[str]]:
        return {q: ts & ids for q, ts in graph.items() if not ts.isdisjoint(ids)}

    def low_hits() -> set[str]:
        return {t for ts in graph.values() for t in ts if t in low}

    def union_count() -> int:
        # Keep the original missed cohort fixed when adding a second file.
        return sum(covered90(spans[t]) for t in missed if t in spans)

    add_hits(paf, "base/")
    missed = low - low_hits()
    one = matching_size(graph)
    low_one = matching_size(restrict(low))
    result = {
        "eligible": len(expressed),
        "low": len(low),
        "one90": one,
        "low_direct": len(low) - len(missed),
        "low_one": low_one,
        "low_min": one - matching_size(restrict(expressed - low)),
        "missed_union90": union_count(),
    }
    if graph_inputs is not None:
        result["continuous"] = exact_graph_paths.compare(missed, *graph_inputs, path_usage=path_usage)
    if extra_paf is not None:
        add_hits(extra_paf, "extra/")
        result.update(
            extra_one90=matching_size(graph) - one,
            extra_low_one=matching_size(restrict(low)) - low_one,
            extra_low_ids=sorted(missed & low_hits()),
            combined_missed_union90=union_count(),
        )
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", type=Path, required=True)
    parser.add_argument("--salmon-quant", type=Path, required=True)
    parser.add_argument("--eligible-ids", type=Path, help="optional target allowlist, one ID per line")
    parser.add_argument("--extra-paf", type=Path)
    exact = parser.add_argument_group("optional exact graph search (supply all four)")
    exact.add_argument("--reference", type=Path, help="cDNA FASTA")
    exact.add_argument("--gfa", type=Path, help="MinTx v3 graph")
    exact.add_argument("--assembly", type=Path, help="baseline assembly FASTA")
    exact.add_argument("--k", type=int, help="observed k from the MinTx report")
    parser.add_argument(
        "--path-usage", action="store_true",
        help="classify exact graph-only spans by segment and link use in MinTx output paths",
    )
    args = parser.parse_args()
    inputs = (args.reference, args.gfa, args.assembly, args.k)
    if 0 < inputs.count(None) < len(inputs) or (args.path_usage and args.gfa is None):
        parser.error("exact search requires --reference, --gfa, --assembly and --k together")
    expressed, low = expression_groups(args.salmon_quant, args.eligible_ids)
    result = summarize(
        args.paf, expressed, low, args.extra_paf,
        graph_inputs=None if args.gfa is None else inputs, path_usage=args.path_usage,
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
