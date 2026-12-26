"""Compare exact full-ID subsets using one RNA PAF per full-catalog labeling."""
from collections import Counter, defaultdict, deque

if __package__:
    from . import selection_recovery as recovery, v3_output_study as study
    from .transcript_output import covered_bases
else:
    import selection_recovery as recovery
    import v3_output_study as study
    from transcript_output import covered_bases

require = study.require


def labels(full, stable):
    """Return mapper ID -> full ID. Assign copies before taking any subset."""
    if not stable:
        return {q: q for q in full}
    copies = defaultdict(deque)
    for q, seq in full.items():
        copies[seq].append(q)
    names = {name: copies[seq].popleft() for name, seq in study.canonical(full).items()}
    require(len(names) == len(full), "canonical label collision")
    return names


def matching(graph):
    """Return one maximum target set, preferring earlier target IDs at ties.

    Augment from targets in sorted order. An accepted target never becomes
    unmatched. Cross-check size against the benchmark's query-side algorithm.
    """
    queries = defaultdict(list)
    for q in sorted(graph):
        for t in graph[q]:
            queries[t].append(q)
    owner = {}
    for start in sorted(queries):
        queue = deque([start])
        parent = {start: None}
        while queue:
            t = queue.popleft()
            for q in queries[t]:
                if q not in owner:
                    while True:
                        owner[q] = t
                        if t == start:
                            break
                        t, q = parent[t]
                    queue.clear()
                    break
                other = owner[q]
                if other not in parent:
                    parent[other] = (t, q)
                    queue.append(other)
    matched = set(owner.values())
    require(len(matched) == len(owner) == recovery.matching_size(graph), "matchings disagree")
    return matched


def within_gene(graph, genes):
    groups = defaultdict(dict)
    for q, hits in graph.items():
        loci = {genes[t] for t in hits}
        if len(loci) == 1:
            groups[loci.pop()][q] = hits
    return {t for subgraph in groups.values() for t in matching(subgraph)}


def evidence(paf, full, names, eligible, reference):
    lengths = {name: len(full[q]) for name, q in names.items()}
    sizes, _, intervals, graphs = recovery.read_evidence(paf, lengths, eligible)
    require(all(t in reference and len(reference[t]) == n for t, n in sizes.items()),
            "PAF target absent or wrong length")
    return ({z: {names[q]: ts for q, ts in graph.items()} for z, graph in graphs.items()},
            {names[q]: hits for q, hits in intervals.items()})


def score(ids, graphs, intervals, full, ref, genes, eligible, low, shallow):
    bi90, bi95 = ({q: ts for q, ts in graphs[z].items() if q in ids} for z in (90, 95))
    short = {t for t in eligible if len(ref[t]) < 500}
    short_q = {q for q in ids if len(full[q]) < 500}
    by_gene = within_gene(bi90, genes)
    counts = Counter(genes[t] for t in by_gene)
    allowed = Counter(genes[t] for t in eligible)
    spans = defaultdict(list)
    for q in ids & intervals.keys():
        for t, a, b in intervals[q]:
            spans[t].append((a, b))
    sets = dict(
        hits90={t for ts in bi90.values() for t in ts},
        hits95={t for ts in bi95.values() for t in ts},
        matches=matching(bi90), matches95=matching(bi95),
        low=matching({q: ts & low for q, ts in bi90.items()}),
        short=matching({q: ts & short for q, ts in bi90.items()}),
        short_query=matching({q: ts for q, ts in bi90.items() if q in short_q}),
        depth_lt5=matching({q: ts for q, ts in bi90.items() if q in shallow}),
        gene_matches=by_gene, genes=set(counts),
        multi={g for g, n in counts.items() if n >= 2},
        union90={t for t, pieces in spans.items() if covered_bases(pieces) * 10 >= 9 * len(ref[t])},
    )
    partial = len((ids & intervals.keys()) - bi90.keys())
    den = len(ids) + len(eligible)
    row = dict(records=len(ids), bases=sum(len(full[q]) for q in ids), targets=len(eligible),
               low_targets=len(low), short_targets=len(short), short_queries=len(short_q),
               depth_lt5_queries=len(ids & shallow), eligible_genes=len(allowed),
               eligible_multi=sum(v >= 2 for v in allowed.values()),
               eligible_extra=len(eligible) - len(allowed), **{k: len(v) for k, v in sets.items()},
               extra=len(by_gene) - len(counts), F1_90=f"{200*len(sets['matches'])/den:.6f}",
               F1_95=f"{200*len(sets['matches95'])/den:.6f}", bilateral=len(bi90),
               partial=partial, residual=len(ids) - len(sets["matches"]) - partial)
    edges = {z: {(q, t) for q, ts in g.items() for t in ts} for z, g in ((90, bi90), (95, bi95))}
    return row, sets, edges, counts


def compare(current, parent):
    """Keep individual IDs, including changes hidden by constant cardinality."""
    _, sets, edges, counts = current
    _, base, original, totals = parent
    changes = {}
    for key in sets:
        if sets[key] != base[key]:
            changes[key] = dict(lost=sorted(base[key] - sets[key]), gained=sorted(sets[key] - base[key]))
    if totals != counts:
        changes["gene_counts"] = {g: [totals[g], counts[g]] for g in sorted(totals.keys() | counts.keys())
                                  if totals[g] != counts[g]}
    diffs = {}
    for z in (90, 95):
        diffs[f"edges{z}_lost"] = len(original[z] - edges[z])
        diffs[f"edges{z}_gained"] = len(edges[z] - original[z])
    return changes, diffs
