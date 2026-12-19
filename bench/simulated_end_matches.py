#!/usr/bin/env python3
"""Check exact reconstruction and gene assignments at both ends of simulated assemblies.

The input truth is the *.transcripts.fa produced by mintx simulate. Only
transcripts that generated fragments contribute sequence. A unique match
to different genes at the two ends is a diagnostic, not proof of a chimera.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

if __package__:
    from .evaluate_real_rnaseq_assemblies import read_fasta
    from .evaluate_sim import revcomp
    from .one_to_one_recovery import sampled_transcripts
else:
    from evaluate_real_rnaseq_assemblies import read_fasta
    from evaluate_sim import revcomp
    from one_to_one_recovery import sampled_transcripts


def sequences(path: Path) -> dict[str, str]:
    result = {}
    for name, _, sequence in read_fasta(path):
        if name in result:
            raise ValueError(f"duplicate sequence ID {name} in {path}")
        if not sequence or set(sequence) - set("ACGTN"):
            raise ValueError(f"expected DNA sequence for {name} in {path}")
        result[name] = sequence
    return result


def gene_map(path: Path) -> dict[str, str]:
    genes = {}
    with path.open() as handle:
        for line_no, raw in enumerate(handle, 1):
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) != 2 or any(x in ("", ".") for x in fields):
                raise ValueError(
                    f"expected transcript ID and gene ID at {path}:{line_no}"
                )
            name, gene = fields
            if name in genes:
                raise ValueError(f"duplicate gene assignment for {name}")
            genes[name] = gene
    return genes


def end_hits(
    truth: dict[str, str],
    genes: dict[str, str],
    assemblies: dict[str, list[str]],
    k: int,
) -> dict[str, set[str]]:
    # Index only the requested ends. Both strands share one set of genes.
    index: dict[str, set[str]] = {}
    for records in assemblies.values():
        for seq in records:
            if len(seq) >= k:
                for end in (seq[:k], seq[-k:]):
                    if "N" not in end and end not in index:
                        index[end] = index[revcomp(end)] = set()
    for name, seq in truth.items():
        gene = genes[name]
        for i in range(len(seq) - k + 1):
            matches = index.get(seq[i : i + k])
            if matches is not None:
                matches.add(gene)
    return index


def canonical(seq: str) -> str:
    return min(seq, revcomp(seq))


def summarize(
    truth_path: Path,
    map_path: Path,
    paths: dict[str, Path],
    lengths: tuple[int, ...] = (54, 75, 100),
) -> dict:
    if not lengths or min(lengths) < 1:
        raise ValueError("end lengths must be positive")
    sampled = sampled_transcripts(truth_path)
    if not sampled:
        raise ValueError("no sampled transcripts")
    truth = {q: s for q, s in sequences(truth_path).items() if q in sampled}
    genes = gene_map(map_path)
    missing = sampled - genes.keys()
    if missing:
        raise ValueError(f"missing gene assignment for {min(missing)}")
    assemblies = {
        label: list(sequences(path).values()) for label, path in paths.items()
    }
    results = {}
    for label, records in assemblies.items():
        distinct = {canonical(seq) for seq in records}
        results[label] = {
            "records": len(records),
            "bases": sum(map(len, records)),
            "duplicates": len(records) - len(distinct),
            "exact_transcripts": sum(
                canonical(seq) in distinct for seq in truth.values()
            ),
            "ends": {},
        }
    for k in lengths:
        index = end_hits(truth, genes, assemblies, k)
        for label, records in assemblies.items():
            matched = unique = different = 0
            for seq in records:
                a = index.get(seq[:k])
                b = index.get(seq[-k:])
                if a and b:
                    matched += 1
                    if len(a) == len(b) == 1:
                        unique += 1
                        different += a != b
            results[label]["ends"][str(k)] = {
                "both_ends_match": matched,
                "both_ends_unique": unique,
                "distinct_gene_ends": different,
            }
    return {"sampled_transcripts": len(sampled), "assemblies": results}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument(
        "--gene-map",
        type=Path,
        required=True,
        help="transcript ID TAB gene ID, no header",
    )
    parser.add_argument(
        "--assembly", action="append", nargs=2, metavar=("NAME", "FASTA"), required=True
    )
    parser.add_argument("--lengths", type=int, nargs="+", default=[54, 75, 100])
    args = parser.parse_args()
    paths = {label: Path(path) for label, path in args.assembly}
    if len(paths) != len(args.assembly):
        parser.error("each assembly must have a distinct name")
    print(
        json.dumps(
            summarize(args.truth, args.gene_map, paths, tuple(args.lengths)), indent=2
        )
    )


if __name__ == "__main__":
    main()
