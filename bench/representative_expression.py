#!/usr/bin/env python3
"""Compare representative choices without changing inferred groups.

Select using only the primary assembly, its original map and full-catalog TPM.
Score the resulting equal-size sets against expressed nuclear RNAs and genes.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
from collections import defaultdict
from pathlib import Path

if __package__:
    from .abundance_refinement import output, read_table
else:
    from abundance_refinement import output, read_table


def choose(lengths, mapping, tpm):
    """Keep the original on TPM ties, then prefer the first FASTA record."""
    groups = defaultdict(list)
    aa = {}
    for tx in lengths:
        rep = mapping[tx]["representative"]
        if rep not in mapping or mapping[rep]["representative"] != rep:
            raise ValueError(f"invalid representative for {tx}")
        groups[rep].append(tx)
        aa[tx] = int(mapping[tx]["orf_aa"])
        if aa[tx] < 0 or not math.isfinite(tpm[tx]) or tpm[tx] < 0:
            raise ValueError(f"invalid ORF or TPM for {tx}")

    result = {
        "longest_orf": set(groups),
        "highest_expression": set(),
        "balanced": set(),
    }
    for rep, members in groups.items():
        if aa[rep] != max(aa[i] for i in members):
            raise ValueError(f"expected longest-ORF representative for {rep}")
        measure = aa if aa[rep] else lengths
        if not aa[rep] and lengths[rep] != max(lengths[i] for i in members):
            raise ValueError(f"expected longest noncoding representative for {rep}")
        allowed = [i for i in members if 10 * measure[i] >= 9 * measure[rep]]
        for name, pool in [("highest_expression", members), ("balanced", allowed)]:
            result[name].add(max(pool, key=lambda i, r=rep: (tpm[i], i == r)))
    return result


def read_genes(path: Path, eligible: set[str]) -> dict[str, str]:
    """Restrict gene-level scoring to unambiguous RefSeq GeneID links."""
    genes = defaultdict(set)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            if line.startswith("#") or "transcript_id=" not in line:
                continue
            fields = line.rstrip().split("\t")
            tags = dict(x.split("=", 1) for x in fields[8].split(";") if "=" in x)
            tx = tags.get("transcript_id")
            if tx in eligible:
                genes[tx].update(
                    re.findall(r"(?:^|,)GeneID:(\d+)(?=,|$)", tags.get("Dbxref", ""))
                )
    return {k: next(iter(ids)) for k, ids in genes.items() if len(ids) == 1}


def score(lengths, mapping, tpm, sets, hits, genes, eligible):
    result = {}
    for name, keep in sets.items():
        gene_hits = {
            q: {genes[t] for t in hits.graph[q] if t in genes}
            for q in keep
            if q in hits.graph
        }
        recovered = hits.matched(keep)
        result[name] = {
            "changed": len(keep - sets["longest_orf"]),
            "records": len(keep),
            "coding": sum(int(mapping[q]["orf_aa"]) > 0 for q in keep),
            "orf_aa": sum(int(mapping[q]["orf_aa"]) for q in keep),
            "selected_tpm": round(math.fsum(tpm[q] for q in keep), 6),
            "recovered": recovered,
            "recovered95": hits.matched(keep, stringent=True),
            "genes": output.matching_size(gene_hits),
            "f1": 200 * recovered / (len(keep) + len(eligible)) if eligible else None,
            "bases": sum(lengths[q] for q in keep),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in (
        "assembly",
        "representative-map",
        "quant",
        "reference-quant",
        "paf",
        "nuclear",
        "gff",
    ):
        parser.add_argument("--" + field, type=Path, required=True)
    args = parser.parse_args()
    if args.quant.samefile(args.reference_quant):
        parser.error("use separate assembly and reference quantification tables")
    lengths = output.lengths_of(args.assembly)
    mapping = read_table(args.representative_map, "transcript", "length", lengths)
    counts = read_table(args.quant, "Name", "Length", lengths)
    tpm = {k: float(v["TPM"]) for k, v in counts.items()}
    sets = choose(lengths, mapping, tpm)
    nuclear = set(args.nuclear.read_text().split())
    eligible = output.ev.read_expressed_transcripts(args.reference_quant) & nuclear
    genes = read_genes(args.gff, eligible)
    hits = output.collect_hits(lengths, args.paf, nuclear, eligible)
    data = {
        "targets": len(eligible),
        "gene_ids": len(set(genes.values())),
        "without_gene_id": len(eligible) - len(genes),
        "scores": score(lengths, mapping, tpm, sets, hits, genes, eligible),
    }
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
