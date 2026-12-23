#!/usr/bin/env python3
"""Compare two corrections of the same direct RNA catalog using minimap2 -c."""

import argparse
import hashlib
import json
import re
from pathlib import Path
from statistics import median

if __package__:
    from .evaluate_real_rnaseq_assemblies import parse_paf
    from .transcript_output import lengths_of
else:
    from evaluate_real_rnaseq_assemblies import parse_paf
    from transcript_output import lengths_of


def best_hits(paf, lengths):
    """Keep low-identity hits too. Conditioning on 95% hides many corrections."""
    best = {}
    for hit in parse_paf(paf):
        q = hit["query"]
        if lengths.get(q) != hit["qlen"]:
            raise ValueError(f"PAF and FASTA disagree for {q}")
        if hit["block"] < 100 or 10 * (hit["qend"] - hit["qstart"]) < 9 * lengths[q]:
            continue
        rank = (hit["matches"], hit["identity"], hit["target"], hit["strand"])
        if q not in best or rank > best[q][0]:
            best[q] = rank, hit
    return {q: hit for q, (_, hit) in best.items()}


def indels(hits):
    inserted = deleted = aligned = 0
    for hit in hits:
        if not hit["cigar"]:
            raise ValueError("indel counts require minimap2 -c")
        aligned += hit["block"]
        for length, op in re.findall(r"(\d+)([ID])", hit["cigar"]):
            if op == "I":
                inserted += int(length)
            else:
                deleted += int(length)
    return {"aligned": aligned, "inserted": inserted, "deleted": deleted}


def compare(previous, new):
    """Inputs are triples of assembly FASTA, cluster TSV and assembly-to-RNA PAF."""
    old_fa, old_tsv, old_paf = previous
    new_fa, new_tsv, new_paf = new
    evidence = old_tsv.read_bytes()
    if evidence != new_tsv.read_bytes():
        raise ValueError("cluster evidence changed")
    old_lengths, new_lengths = lengths_of(old_fa), lengths_of(new_fa)
    if old_lengths.keys() != new_lengths.keys():
        raise ValueError("catalog IDs changed")
    a, b = best_hits(old_paf, old_lengths), best_hits(new_paf, new_lengths)
    both = a.keys() & b.keys()
    paired = [
        q
        for q in both
        if a[q]["target"] == b[q]["target"] and a[q]["strand"] == b[q]["strand"]
    ]
    delta = [100 * (b[q]["identity"] - a[q]["identity"]) for q in paired]
    result = {
        "records": len(old_lengths),
        "paired": len(paired),
        "switched": len(both) - len(paired),
        "lost": len(a.keys() - b.keys()),
        "gained": len(b.keys() - a.keys()),
        "neither": len(old_lengths) - len(a.keys() | b.keys()),
        "higher": sum(d > 0 for d in delta),
        "lower": sum(d < 0 for d in delta),
        "same": delta.count(0),
        "evidence_sha256": hashlib.sha256(evidence).hexdigest(),
    }
    for prefix, hits in (("previous", a), ("new", b)):
        identities = [100 * hits[q]["identity"] for q in paired]
        result[prefix + "_pct"] = round(median(identities), 4) if paired else None
        for key, count in indels(hits[q] for q in paired).items():
            result[prefix + "_" + key] = count
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("--previous", "--new"):
        parser.add_argument(
            option,
            type=Path,
            required=True,
            nargs=3,
            metavar=("FASTA", "EVIDENCE", "PAF"),
        )
    args = parser.parse_args()
    print(json.dumps(compare(args.previous, args.new), indent=2))


if __name__ == "__main__":
    main()
