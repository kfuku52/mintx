#!/usr/bin/env python3
"""Evaluate transcript ranking on frozen Mintx candidates, never on reference TPM.

Use Salmon quant --dumpEq (without weights) on the *assembly*. The nuclear
list, reference quantification and assembly-to-reference PAF are for scoring
only. A record cap is an experimental control, not a suggested CLI default.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

if __package__:
    from . import transcript_output as output
else:
    import transcript_output as output


@dataclass(frozen=True)
class Evidence:
    length: int
    depth: float
    bridges: int
    unique: int
    count: float
    tpm: float


def unique_counts(path: Path, lengths: dict[str, int]) -> Counter[str]:
    """Use the class file's name table. Never assume FASTA or quant.sf order."""
    counts: Counter[str] = Counter()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        n, classes = int(stream.readline()), int(stream.readline())
        if n != len(lengths) or classes < 0:
            raise ValueError("invalid equivalence class header")
        names = [stream.readline().strip() for _ in range(n)]
        if set(names) != lengths.keys():
            raise ValueError("equivalence class names disagree with assembly")
        for _ in range(classes):
            size, *ids, count = map(int, stream.readline().split())
            if (
                size < 1
                or len(ids) != size
                or len(set(ids)) != size
                or min(ids) < 0
                or max(ids) >= n
                or count < 0
            ):
                raise ValueError("invalid unweighted equivalence class")
            if size == 1:
                counts[names[ids[0]]] += count
        if stream.read().strip():
            raise ValueError("extra equivalence classes")
    return counts


def read_table(path: Path, name: str, length: str, lengths: dict[str, int]) -> dict:
    rows = {}
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row[name]
            if key in rows or lengths.get(key) != int(row[length]):
                raise ValueError(f"duplicate or mismatched record {key} in {path}")
            rows[key] = row
    if rows.keys() != lengths.keys():
        raise ValueError(f"incomplete table {path}")
    return rows


def evidence(
    lengths: dict[str, int], confidence: Path, quant: Path, eq: Path
) -> dict[str, Evidence]:
    conf = read_table(confidence, "transcript", "length", lengths)
    rows = read_table(quant, "Name", "Length", lengths)
    unique = unique_counts(eq, lengths)
    result = {}
    for key, length in lengths.items():
        depth = float(conf[key]["mean_depth"])
        bridges = int(conf[key]["fragment_bridges"])
        count, tpm = float(rows[key]["NumReads"]), float(rows[key]["TPM"])
        if not all(math.isfinite(x) and x >= 0 for x in (depth, bridges, count, tpm)):
            raise ValueError(f"invalid support for {key}")
        result[key] = Evidence(length, depth, bridges, unique[key], count, tpm)
    return result


def rankings(rows: dict[str, Evidence], cap: int) -> dict[str, set[str]]:
    """Each ablation uses stable FASTA order at ties. Only G adds EM credit to F."""
    if not 0 <= cap <= len(rows):
        raise ValueError("record cap outside assembly")

    def top(score):
        return set(sorted(rows, key=lambda key: score(rows[key]), reverse=True)[:cap])

    def supported(r, count):
        # Keep length as the primary scale. Saturate strong expression and
        # distinguish a graph bridge from a reference splice annotation.
        return r.length * (1 + math.log1p(count) / 4 + 0.25 * bool(r.bridges))

    return {
        "length": top(lambda r: r.length),
        "depth": top(lambda r: r.depth),
        "tpm": top(lambda r: r.tpm),
        "count": top(lambda r: r.count),
        "unique": top(lambda r: r.unique),
        "length_depth": top(lambda r: supported(r, r.depth)),
        "support": top(lambda r: supported(r, r.unique)),
        "support_em": top(lambda r: supported(r, r.count)),
    }


def selections(rows: dict[str, Evidence], cap: int) -> dict[str, set[str]]:
    result = {"all": set(rows)}
    for prefix, n in [("matched", cap), ("keep80", len(rows) * 4 // 5)]:
        for mode, keep in rankings(rows, n).items():
            result[f"{prefix}_{mode}"] = keep
    result["ge200"] = {q for q, r in rows.items() if r.length >= 200}
    for mode, supported in [
        ("unique", lambda r: r.unique >= 2),
        ("em", lambda r: r.count >= 2),
    ]:
        result[f"protect_{mode}"] = {
            q for q, r in rows.items() if r.length >= 300 or r.bridges or supported(r)
        }
    return result


def evaluate(lengths, sets, paf, eligible, nuclear):
    hits = output.collect_hits(lengths, paf, nuclear, eligible)
    result = {}
    for label, keep in sets.items():
        n = hits.matched(keep)
        result[label] = {
            "records": len(keep),
            "bases": sum(lengths[q] for q in keep),
            "recovered": n,
            "recovered95": hits.matched(keep, stringent=True),
            "f1": 200 * n / (len(eligible) + len(keep)) if eligible else None,
            "partial": len(hits.partial & keep),
            "union90": hits.union90(keep),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in (
        "assembly",
        "confidence",
        "candidate-quant",
        "eq",
        "paf",
        "nuclear",
        "reference-quant",
    ):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument("--records", type=int, required=True)
    args = parser.parse_args()
    if args.reference_quant.samefile(args.candidate_quant):
        parser.error("candidate and reference quantification must be separate")
    lengths = output.lengths_of(args.assembly)
    rows = evidence(lengths, args.confidence, args.candidate_quant, args.eq)
    sets = selections(rows, args.records)
    nuclear = set(args.nuclear.read_text().split())
    eligible = output.ev.read_expressed_transcripts(args.reference_quant) & nuclear
    print(json.dumps(evaluate(lengths, sets, args.paf, eligible, nuclear), indent=2))


if __name__ == "__main__":
    main()
