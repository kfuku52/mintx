"""Whole-record substitutions. No run, taxon, expression or reference inputs."""
from collections import Counter
import csv
import json
from pathlib import Path
import sys

import v3_swissprot_study_select as study

MODES = ("orf", "strict", "balanced", "relaxed")
LONG = 120


def catalogs(base):
    full, rep = (study.catalog(base / name) for name in ("full.fa", "rep.fa"))
    if list(rep) != [tx for tx in full if tx in rep] or any(full[k] != v for k, v in rep.items()):
        raise ValueError("original representatives differ from full")
    groups = {}
    with (base / "map.tsv").open() as stream:
        for tx, row in zip(full, csv.DictReader(stream, delimiter="\t"), strict=True):
            old = row["representative"]
            if (tx != row["transcript"] or int(row["length"]) != full[tx][0]
                    or old not in rep or (tx == old) != (tx in rep)):
                raise ValueError("bad group or length")
            groups[tx] = old
    return full, rep, groups


def validate(full, rep, groups, output, swaps):
    if (list(output) != [tx for tx in full if tx in output]
            or any(full[k] != v for k, v in output.items())
            or Counter(groups[k] for k in output) != Counter(rep.keys())
            or {groups[k]: k for k in output if k not in rep} != swaps):
        raise ValueError("changed record, order, group count or swap list")


def features(out, full):
    orfs, lengths = {tx: set() for tx in full}, {}
    with (out / "occ.tsv").open() as stream:
        for tx, key, lo, hi, strand in csv.reader(stream, delimiter="\t"):
            q, a, b = int(key), int(lo), int(hi)
            n, rem = divmod(b-a, 3)
            if (rem or n < 30 or not 0 <= a < b <= full[tx][0] or strand not in ("+", "-")
                    or lengths.setdefault(q, n) != n):
                raise ValueError("invalid peptide interval")
            orfs[tx].add(q)
    seeds = {}
    with (out / "seeds.tsv").open() as stream:
        for tx, row in zip(full, csv.reader(stream, delimiter="\t"), strict=True):
            if tx != row[0]:
                raise ValueError("seed inventory")
            seeds[tx] = set(map(int, row[1:]))
    return orfs, lengths, seeds


def supported(out, lengths):
    queries = study.catalog(out / "query.faa")
    if any(lengths[int(q[1:])] != size for q, (size, _) in queries.items()):
        raise ValueError("query length")
    best = {}
    with (out / "hits.tsv").open() as stream:
        for row in csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
            ranks, _ = study.support([row], queries)
            for name, rank in ranks.items():
                q = int(name[1:])
                # Stable tie-break independent of the hit file ordering.
                best[q] = max(best.get(q, ()), (rank, row[1]))
    return best


def copies(features, reps):
    return Counter(value for tx in reps for value in features[tx])


def delta(before, after, counts):
    """New, lost, newly duplicated, no longer duplicated. One vote per record."""
    inc, dec = after - before, before - after
    return ({x for x in inc if not counts[x]}, {x for x in dec if counts[x] == 1},
            {x for x in inc if counts[x] == 1}, {x for x in dec if counts[x] == 2})


def choose(mode, groups, orfs, lengths, seeds, best):
    if mode not in MODES:
        raise ValueError(mode)
    control = mode == "orf"
    long = {tx: {q for q in qs if lengths[q] >= LONG} for tx, qs in orfs.items()}
    if control:
        proof = long
    else:
        proof = {tx: {best[q][1] for q in qs if q in best} for tx, qs in orfs.items()}
    annotated = set() if control else set(best)
    protected = {tx: qs | (orfs[tx] & annotated) for tx, qs in long.items()}
    reps = set(groups.values())
    pc, oc, sc = (copies(f, reps) for f in (proof, protected, seeds))

    # Rank prospective gains once. Recheck all witnesses against the live
    # catalog, including earlier winners, before accepting any replacement.
    proposals = []
    for tx, old in groups.items():
        if tx == old:
            continue
        novel = {p for p in proof[tx] if not pc[p]}
        if not novel:
            continue
        if control:
            rank = max(lengths[q] for q in novel)
        else:
            rank = max(best[q][0] for q in orfs[tx] if q in best and best[q][1] in novel)
        proposals.append(((len(novel), rank, -len(seeds[tx])), tx))

    swaps, audit = {}, []
    for _, tx in sorted(proposals, key=lambda x: x[0], reverse=True):
        old = groups[tx]
        if old in swaps:
            continue
        gain, lost, dup, cleared = delta(proof[old], proof[tx], pc)
        if not gain or lost or len(dup) > len(cleared):
            continue
        _, missing, extra, reduced = delta(protected[old], protected[tx], oc)
        shared_in = sum(sc[w] > 0 for w in seeds[tx] - seeds[old])
        shared_out = sum(sc[w] > 1 for w in seeds[old] - seeds[tx])
        if mode != "relaxed" and (dup or extra or shared_in > shared_out):
            continue
        if mode == "balanced":
            # Allow a variant with the same reviewed target, or loss of
            # unsupported shorter ORFs, while protecting long unknown ORFs.
            if any((best[q][1] not in proof[tx] if q in best else lengths[q] >= 200)
                   for q in missing):
                continue
        elif mode == "relaxed":
            if len(extra) > len(reduced):
                continue
        elif (missing or any(oc[q] for q in protected[tx] - protected[old])
              or any(pc[p] for p in proof[tx] - proof[old])):
            continue
        swaps[old] = tx
        audit.append(dict(old=old, new=tx, gain=sorted(gain), missing=sorted(missing),
                          new_duplicates=sorted(dup), resolved=sorted(cleared),
                          shared_in=shared_in, shared_out=shared_out))
        for table, counts in ((proof, pc), (protected, oc), (seeds, sc)):
            counts.subtract(table[old])
            counts.update(table[tx])
    winners = (reps - swaps.keys()) | set(swaps.values())
    if pc != copies(proof, winners) or oc != copies(protected, winners):
        raise ValueError("copy accounting")
    return dict(swaps=swaps, decisions=audit, proposals=len(proposals))


def select(base, out, mode):
    full, rep, groups = catalogs(base)
    orfs, lengths, seeds = features(out, full)
    best = {} if mode == "orf" else supported(out, lengths)
    result = choose(mode, groups, orfs, lengths, seeds, best)
    result.update(distinct=len(lengths), qualifying=len(best))
    path = out / (mode + ".fa")
    swaps = result["swaps"]
    with path.open("xb") as stream:
        for tx, (_, raw) in full.items():
            if swaps.get(groups[tx], groups[tx]) == tx:
                stream.write(b">" + raw)
    validate(full, rep, groups, study.catalog(path), swaps)
    (out / (mode + ".json")).write_text(json.dumps(result, sort_keys=True) + "\n")


if __name__ == "__main__":
    select(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
