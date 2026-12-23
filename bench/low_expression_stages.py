"""Join read-only probe observations by target. Percentages use integer arithmetic."""

from collections import Counter, defaultdict

if __package__:
    from .evaluate_real_rnaseq_assemblies import parse_paf, read_fasta
    from .exact_graph_paths import reverse
    from .one_to_one_recovery import matching_size
else:
    from evaluate_real_rnaseq_assemblies import parse_paf, read_fasta
    from exact_graph_paths import reverse
    from one_to_one_recovery import matching_size

GATES = ("construction", "simplification", "path", "output", "unresolved")
SPARSE = ("built", "fraction", "simplified")
STAGES = (*SPARSE, "compact", "bridged", "proposal", "final")
PROPOSALS = {"walk", "coding", "rephase"}
FILTERS = {"length", "depth", "prefix", "singleton", "weak_tail", "incomplete"}


def passes(row, key, pct=90):
    return row[key] >= 100 and 100 * row[key] >= pct * row["length"]


def classify(r, pct=90):
    """Classify measured sequence losses. Retain regained or conflicting evidence separately."""
    if r["edge"]:
        return "edge"
    if not passes(r, "raw", pct):
        return "insufficient"
    states = [passes(r, k, pct) for k in STAGES]
    if any(not a and b for a, b in zip(states, states[1:])):
        return "unresolved"
    if r["filtered_hit"] != "." and not passes(r, "filtered", pct):
        return "unresolved"
    if not states[0]:
        return "construction"
    if not all(states[1:5]):
        return "simplification"
    if not states[5]:
        return "path"
    return "output"


def summarize(stats, rows):
    totals = Counter(classify(r) for r in rows)
    if (len(rows) != stats["low"] or len({r["target"] for r in rows}) != stats["low"]
            or totals["edge"] != stats["matched"] + stats["competition"]
            or stats["competition"] < 0 or stats["matched"] < 0):
        raise ValueError("inconsistent low targets, matching or competition")
    counts = {k: totals[k] for k in ("insufficient", *GATES)}
    if totals["edge"] + sum(counts.values()) != stats["low"]:
        raise ValueError("non-exhaustive partition")
    supported = [r for r in rows if not r["edge"] and passes(r, "raw")]
    control = [r for r in rows if r["edge"] and passes(r, "raw")]
    sensitivity = {f"raw{p}": sum(not r["edge"] and passes(r, "raw", p) for r in rows)
                   for p in (80, 85, 90, 95)}
    return dict(**stats, **counts, **sensitivity,
                specific=sum(r["unique"] > 0 for r in supported),
                specific2=sum(r["unique2"] > 0 for r in supported),
                twice90=sum(passes(r, "twice") for r in supported),
                edge_raw90=len(control), edge_final90=sum(passes(r, "final") for r in control),
                **{f"{s}90": sum(passes(r, s) for r in supported) for s in STAGES})


def witness(words):
    if not words:
        return dict(nodes=0, repeat=0, unused_nodes=0, unused_links=0, min_link=".", witness=".")
    path = [w.split(":") for w in words]
    if any(len(p) != 9 for p in path):
        raise ValueError("malformed walk")
    return dict(nodes=len(path), repeat=int(len({p[0][:-1] for p in path}) < len(path)),
                unused_nodes=sum(p[6] == "0" for p in path),
                unused_links=sum(p[5] == "0" for p in path[1:]),
                min_link=min((int(p[3]) for p in path[1:]), default="."),
                witness=",".join(words))


def graphs(tmp, watched):
    for stage in (*SPARSE, "compact", "bridged"):
        seen = set()
        for line in (tmp / stage).read_text().splitlines():
            name, n, *extra = line.split()
            r = watched[name]
            if name in seen or not 0 <= int(n) <= r["length"]:
                raise ValueError(f"invalid {stage} for {name}")
            r[stage] = int(n)
            if stage in SPARSE:
                absent, blocks, gaps = extra
                r[stage + "_missing"] = int(absent)
                r[stage + "_gaps"] = gaps
                if int(blocks) != (0 if gaps == "." else len(gaps.split(","))):
                    raise ValueError("gap count mismatch")
            if stage == "bridged":
                r.update(witness(extra))
            seen.add(name)
        if seen != watched.keys():
            raise ValueError(f"incomplete {stage} snapshot")
    flanks = defaultdict(list)
    for line in (tmp / "links").read_text().splitlines():
        name, *values = line.split()
        flanks[name].append(":".join(values))
    for name, r in watched.items():
        r["gap_links"] = ",".join(flanks[name]) or "."
        if not (r["built"] >= r["fraction"] >= r["simplified"]
                and r["built_missing"] <= r["fraction_missing"] <= r["simplified_missing"]):
            raise ValueError("sparse graph gained sequence during pruning")


def transition_queries(tmp, seqs, watched, k):
    queries = {}
    absent, weak = Counter(), Counter()
    for line in (tmp / "transitions").read_text().splitlines():
        name, pos, gap, count, rival, varied = line.split()
        seq = seqs[name][int(pos):int(pos) + int(gap) + k]
        if len(seq) != int(gap) + k:
            raise ValueError("transition extends beyond reference")
        queries[":".join(line.split())] = seq
        (absent if count == "0" else weak)[name] += 1
    for name, r in watched.items():
        if (absent[name] != r["built_missing"]
                or weak[name] != r["fraction_missing"] - r["built_missing"]):
            raise ValueError(f"transition mismatch at {name}")
    return queries


def add_crossings(watched, queries, results):
    crosses = defaultdict(list)
    keys = []
    for line in results:
        key, n = line.split()
        keys.append(key)
        name, fields = key.split(":", 1)
        crosses[name].append(f"{fields}:{int(n)}")
    if keys != list(queries):
        raise ValueError("incomplete raw transition scan")
    for name, r in watched.items():
        r["crossings"] = ",".join(crosses[name]) or "."


def linear(tmp, watched, seqs, report):
    verify = defaultdict(list)
    hits = defaultdict(list)
    for line in (tmp / "linear").read_text().splitlines():
        name, source, idx, *fields = line.split()
        n, start, offset, qlen, rev = map(int, fields)
        if source == "final":
            ident = "tx" + idx
        elif source in FILTERS:
            ident = f"filtered_{source}_{idx}"
        elif source in PROPOSALS:
            ident = source
        else:
            raise ValueError(f"unknown proposal {source}")
        if source not in PROPOSALS:
            verify[ident].append((name, n, start, offset, qlen, rev))
        hits[name].append((source, n, ident, qlen, start, offset, rev))
    # Compare actual emitted/audited records to the in-memory spans.
    count = 0
    for fa in ("base.fa", "filtered.fa"):
        for ident, _, seq in read_fasta(tmp / fa):
            count += int(fa == "filtered.fa")
            for name, n, start, offset, qlen, rev in verify.pop(ident, ()):
                query = reverse(seq) if rev else seq
                part = seqs[name][start:start + n]
                if len(seq) != qlen or len(part) != n or query[offset:offset + n] != part:
                    raise ValueError("probe span not in FASTA")
    if verify or count != sum(int(report[f"filtered_{k}_records"]) for k in FILTERS):
        raise ValueError("FASTA record missing or filtered count differs")
    for name, r in watched.items():
        matches = sorted(set(hits[name]))
        for column, kinds in (("proposal", PROPOSALS | FILTERS), ("filtered", FILTERS),
                              ("final", {"final"})):
            r[column] = max((n for kind, n, *_ in matches if kind in kinds), default=0)
        r["spans"] = ",".join(":".join(map(str, m[1:])) for m in matches) or "."
        r["exact_tx"] = ",".join(sorted({ident for kind, n, ident, *_ in matches
                                         if kind == "final" and 10 * n >= 9 * r["length"]})) or "."


def assign_edges(rows, graph, matched):
    """Find a reproducible set of unmatched IDs and all individually dispensable ones."""
    direct = {r["target"] for r in rows if r["edge"]}
    if direct != {t for ids in graph.values() for t in ids} or matching_size(graph) != matched:
        raise ValueError("low alignment graph disagrees with panel score")

    def dispensable(skip):
        return matching_size({q: ids - skip for q, ids in graph.items()}) == matched

    options = {t for t in direct if dispensable({t})} if matched < len(direct) else set()
    unused = set()
    for t in sorted(options):
        if dispensable(unused | {t}):
            unused.add(t)
    if len(direct - unused) != matched:
        raise ValueError("matching assignment failed")
    for r in rows:
        if r["edge"]:
            r["assignment"] = "competition" if r["target"] in unused else "matched"
            r["can_lose"] = int(r["target"] in options)


def alignments(tmp, rows, matched):
    graph = defaultdict(set)
    by_id = {r["target"]: r for r in rows}
    for r in rows:
        r["filtered_hit"] = r["best_paf"] = r["exact_paf"] = "."
    for file in ("base", "filtered"):
        ranks = {}
        for hit in parse_paf(tmp / f"{file}.paf"):
            r = by_id.get(hit["target"])
            if r is None or hit["identity"] < 0.95 or hit["block"] < 100:
                continue
            ident = hit["query"]
            qs = hit["qend"] - hit["qstart"]
            ts = hit["tend"] - hit["tstart"]
            qc, tc = qs / hit["qlen"], ts / hit["tlen"]
            if file == "filtered":
                if min(qc, tc) >= 0.9:
                    r["filtered_hit"] = ident
                continue
            if min(qc, tc) >= 0.9:
                graph[ident].add(r["target"])
            if r["edge"] or not passes(r, "raw", 80):
                continue
            rank = (min(qc, tc), tc, qc, hit["identity"])
            for key in ("best_paf", "exact_paf"):
                if key == "exact_paf" and ident not in r["exact_tx"].split(","):
                    continue
                if rank > ranks.get((r["target"], key), ()):
                    ranks[r["target"], key] = rank
                    r[key] = f"{ident}:{qs}/{hit['qlen']}:{ts}/{hit['tlen']}"
    assign_edges(rows, graph, matched)
