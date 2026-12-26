"""Blind shortlist and matched decisions. No reference, species or score inputs."""
from pathlib import Path
import sys

import v3_swissprot_swap_select as swap
from v3_swissprot_study_panel import read, require, save
from v3_swissprot_study_select import catalog
from v3_swissprot_swap_short import covered

MODES = ("confident", "unverified", "hybrid")


def shortlist(full, groups, orfs, lengths, seeds, peptides):
    reps = set(groups.values())
    present = swap.copies(orfs, reps)
    copies = swap.copies(seeds, reps)
    ranked = []
    for tx, old in groups.items():
        if tx == old:
            continue
        added = orfs[tx] - orfs[old]
        drivers = [q for q in added if lengths[q] >= 60]
        if not drivers or any(present[q] for q in added):
            continue
        before, after = full[old][0], full[tx][0]
        words = len(seeds[old])
        kept = len(seeds[old] & seeds[tx])
        if not (95*before <= 100*after <= 150*before and words and 4*kept >= 3*words):
            continue
        incoming = seeds[tx] - seeds[old]
        outgoing = seeds[old] - seeds[tx]
        if sum(copies[k] > 0 for k in incoming) > sum(copies[k] > 1 for k in outgoing):
            continue
        # Protect every displaced ORF locally, even short or non-primary ORFs.
        # Both sides of a difference are necessarily in the variable FASTA.
        lost = orfs[old] - orfs[tx]
        if any(not any(covered(peptides[q], peptides[p]) for p in added) for q in lost):
            continue
        longest = max(map(lengths.get, drivers))
        confident = (not lost and longest >= 150 and 10*kept >= 9*words
                     and before <= after and 5*after <= 6*before)
        changed = incoming | outgoing
        rank = (confident, longest, -len(changed))
        row = dict(old=old, new=tx, confident=confident, drivers=sorted(drivers), lost=sorted(lost))
        ranked.append((rank, row, added, changed))

    # Reserve conflicts before searching. Any subset can then be committed:
    # no new peptide repeats and no two swaps modify the same word count.
    used, gains, touched = set(), set(), set()
    proposals = []
    for _, row, added, changed in sorted(ranked, key=lambda x: x[0], reverse=True):
        if row["old"] in used or gains & added or touched & changed:
            continue
        used.add(row["old"])
        gains.update(added)
        touched.update(changed)
        proposals.append(row)
    return dict(eligible=len(ranked), proposals=proposals)


def requests(plan):
    return {q for row in plan["proposals"] if not row["confident"]
            for q in row["drivers"] + row["lost"]}


def variable(out):
    return {int(k[1:]): data for k, data in catalog(out/"query.faa").items()}


def reduce_queries(out, plan):
    records = variable(out)
    with (out/"reduced/query.faa").open("xb") as stream:
        for q in sorted(requests(plan)):
            stream.write(b">" + records[q][1])


def supported(out, plan):
    if not requests(plan):
        return {}
    return swap.supported(out/"reduced", {int(k): v for k, v in plan["lengths"].items()})


def decide(plan, mode, best):
    require(mode in MODES and (not best or mode == "hybrid" and best.keys() <= requests(plan)),
            "unexpected search evidence")
    used, swaps, review = set(), {}, []
    for row in plan["proposals"]:
        old = row["old"]
        if not row["confident"]:
            if mode == "confident":
                continue
            if mode == "hybrid":
                hits = sorted({best[q][1] for q in row["drivers"] if q in best})
                if any(q in best for q in row["lost"]):
                    reason = "supported_loss"
                elif not hits:
                    reason = "unsupported"
                elif used.intersection(hits):
                    reason = "repeat_subject"
                else:
                    reason = "verified"
                    used.update(hits)
                review.append(dict(old=old, subjects=hits, reason=reason))
                if reason != "verified":
                    continue
        swaps[old] = row["new"]
    return dict(swaps=swaps, review=review, qualifying=len(best))


def run(base, out, stage):
    if stage == "reduce":
        reduce_queries(out, read(out/"plan.json"))
        return
    full, rep, groups = swap.catalogs(base)
    if stage == "plan":
        orfs, lengths, seeds = swap.features(out, full)
        peptides = {q: raw.partition(b"\n")[2].strip() for q, (_, raw) in variable(out).items()}
        require(all(len(v) == lengths[q] for q, v in peptides.items()), "peptide length")
        plan = shortlist(full, groups, orfs, lengths, seeds, peptides)
        plan["lengths"] = {str(q): lengths[q] for q in sorted(requests(plan))}
        save(out/"plan.json", plan)
        return
    plan = read(out/"plan.json")
    best = supported(out, plan) if stage == "hybrid" else {}
    result = decide(plan, stage, best)
    swaps = result["swaps"]
    path = out/(stage+".fa")
    with path.open("xb") as stream:
        for tx, (_, raw) in full.items():
            if swaps.get(groups[tx], groups[tx]) == tx:
                stream.write(b">" + raw)
    swap.validate(full, rep, groups, catalog(path), swaps)
    save(path.with_suffix(".json"), result)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
