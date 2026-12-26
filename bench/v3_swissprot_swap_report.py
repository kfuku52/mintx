"""Recheck catalog, witness and marker files and export portable evidence."""
from collections import Counter
import csv

from v3_swissprot_swap import (BACTERIA, BENCH, MODES, RUNS, STEM, TRIALS, check, code, digest,
                               historical, paths, prior, read, require, save, sha, study)

FIELDS = """run panel code catalog swaps records bases delta_bases short targets cds gained lost
short_targets short_hits short_gained short_lost duplicate_cds duplicate_gained duplicate_lost
incidences multi genes genes_recovered duplicate_genes rna_targets bi90 bi95 f1 f1_95 partial
chimera C D n delta_C delta_D delta_duplicate_cds first_s warm_s cpu_s rss_bytes
extract_s search_s post_s fasta_sha256 recovered_sha256 short_sha256""".split()


def costs(mode, trials):
    if mode not in MODES:
        return {}
    keys = ["extract", mode] + ([] if mode == "orf" else ["search"])
    def total(name, field):
        return round(sum(trials[name]["times"][k][field] for k in keys), 6)
    warm = trials["warm"]["times"]
    return dict(first_s=total("first", "seconds"), warm_s=total("warm", "seconds"),
                cpu_s=total("warm", "cpu_seconds"), rss_bytes=max(warm[k]["rss_bytes"] for k in keys),
                extract_s=warm["extract"]["seconds"], post_s=warm[mode]["seconds"],
                search_s=warm["search"]["seconds"] if mode != "orf" else 0)


def checked_sets(fa, metrics, bacterial):
    outputs = {".fa": "fasta", ".sets.json": "sets", ".markers": "marker", ".summary": "summary"}
    if bacterial:
        outputs[".paf"] = "genome_paf"
    else:
        outputs.update({".rna.paf": "rna_paf", ".genome.paf": "genome_paf"})
    for suffix, key in outputs.items():
        require(sha(fa.with_suffix(suffix)) == metrics[key+"_sha256"], "changed "+key)
    sets = read(fa.with_suffix(".sets.json"))
    hits = sets["hits"]
    require(all(ids == sorted(set(ids)) for ids in hits.values())
            and sets["recovered"] == sorted(set().union(*hits.values()))
            and set(sets["small"]) <= set(sets["recovered"])
            and all(metrics[k] == v for k, v in prior.multiplicity(hits).items()),
            "witness recount")
    for field, stat, key in (("recovered", "cds", "recovered"), ("small", "short_hits", "short")):
        ids = sets[field]
        require(ids == sorted(set(ids)) and len(ids) == metrics[stat]
                and digest(ids) == metrics[key+"_sha256"], "ID recount")
    calls = Counter(sets["calls"].values())
    require(metrics["C"] == calls["D"] + calls["S"] and metrics["D"] == calls["D"]
            and metrics["n"] == calls.total(), "marker recount")
    return sets


def duplicates(sets):
    counts = Counter(k for ids in sets["hits"].values() for k in ids)
    return {k for k, n in counts.items() if n > 1}


def gene_counts(hits, spans):
    counts = Counter(gene for ids in hits.values() for gene in {spans[k]["gene"] for k in ids})
    return dict(genes=len({v["gene"] for v in spans.values()}), genes_recovered=len(counts),
                duplicate_genes=sum(n > 1 for n in counts.values()))


def sample(work, run):
    trials = check(work, run)
    dest = work/run
    scored = read(dest/"scores.json")
    require(scored["freeze_sha256"] == sha(work/"freeze.json"), "score provenance")
    bacterial = run in BACTERIA
    meta = scored["inputs"]
    require(sha(dest/"eligible.json") == meta["eligible_sha256"]
            and all(sha(dest/k) == h for k, h in meta["references"].items()), "scoring inputs")
    if not bacterial:
        require(sha(dest/"quant.sf") == meta["quant_sha256"] and sha(dest/"spans.json") == meta["spans_sha256"]
                and sha(dest/"base/full.cds.paf") == meta["cds_paf_sha256"], "eukaryotic inputs")
        spans = read(dest/"spans.json")
    catalogs = paths(work, run)
    metrics = scored["scores"]
    sets = {m: checked_sets(f, metrics[m], bacterial) for m, f in catalogs.items()}
    rep = metrics["rep"]
    baseline = duplicates(sets["rep"])
    changes, counts, rows = {}, {}, []
    for mode, fa in catalogs.items():
        result = metrics[mode]
        detail = sets[mode]
        delta = prior.turnover(sets["rep"], detail)
        dup = duplicates(detail)
        delta["duplicate"] = dict(gained=sorted(dup-baseline), lost=sorted(baseline-dup))
        require(len(dup) == result["duplicate_cds"], "duplicate recount")
        changes[mode] = delta
        if mode != "full":
            require(all(sets["full"]["hits"].get(k) == ids for k, ids in detail["hits"].items())
                    and all(detail["hits"].get(k) == sets["full"]["hits"].get(k)
                            for k in prior.r.fasta(fa)), "inconsistent full-catalog witnesses")
        swaps = ""
        if mode in MODES:
            decisions = read(fa.with_suffix(".json"))
            counts[mode] = {k: decisions[k] for k in ("distinct", "qualifying", "proposals")}
            swaps = len(decisions["swaps"])
            counts[mode].update(swaps=swaps, multi_in=sum(len(detail["hits"].get(tx, [])) > 1
                                                         for tx in decisions["swaps"].values()))
        row = dict(run=run, panel="bacteria" if bacterial else "eukaryotes", code=code(run),
                   catalog=mode, swaps=swaps, **result, **costs(mode, trials))
        for prefix, key in (("", "recovered"), ("short_", "small"), ("duplicate_", "duplicate")):
            for field in ("gained", "lost"):
                row[prefix+field] = len(delta[key][field])
        for key in ("bases", "C", "D", "duplicate_cds"):
            row["delta_"+key] = result[key]-rep[key]
        if not bacterial:
            row.update(gene_counts(detail["hits"], spans))
        rows.append({k: row.get(k, "") for k in FIELDS})
    if not bacterial:
        scored["historical"] = {m: {k: int(historical(run)[m][k]) for k in
                                    ("eligible", "matches", "matches95", "chim", "C", "D")}
                                for m in ("full", "rep")}
    with (dest/"first/query.faa").open() as stream:
        queries = sum(line.startswith(">") for line in stream)
    with (dest/"first/occ.tsv").open() as stream:
        occurrences = sum(1 for _ in stream)
    scored.update(changes_from_rep=changes, selection=counts, queries=queries, occurrences=occurrences,
                  trials=trials, score_sha256=sha(dest/"scores.json"))
    return rows, scored


def report(work):
    euk_index = work/prior.panel.INDEX.with_name(f"local-{prior.p.LINEAGE_SHA}.idx")
    meta = dict(base="40689ee2e899eda8597ca9a08f23dd2cac10c646",
                build=study.panel.verified(work), freeze=read(work/"freeze.json"),
                freeze_sha256=sha(work/"freeze.json"), samples={}, report_sha256=sha(BENCH/(STEM+"_report.py")),
                eukaryotic_lineage_sha256=prior.p.LINEAGE_SHA, eukaryotic_index_sha256=sha(euk_index),
                assembly_options=prior.OPTIONS, bacterial_options="-x asm5 -c --eqx".split(),
                alignment_threads=2, completeness_threads=prior.THREADS, cds_extra_options=["--eqx"],
                rna_options=prior.worker.ev.REFERENCE_ALIGNMENT_OPTIONS,
                genome_options=prior.worker.ev.GENOME_ALIGNMENT_OPTIONS)
    rows = []
    for run in RUNS:
        values, meta["samples"][run] = sample(work, run)
        rows.extend(values)
    path = work/(STEM+".tsv")
    with path.open("w") as out:
        writer = csv.DictWriter(out, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    meta.update(tsv_sha256=sha(path))
    save(work/(STEM+".json"), meta)
    print(len(rows), "verified rows", meta["tsv_sha256"])
