"""Offline checks, descriptive attribution and public measurements."""
from collections import defaultdict
import csv

from v3_swissprot_study import (CATALOGS, MODES, RUNS, STEM, code_hashes, files, genus, panel,
                               prior, read, require, save, selector, sha, validate)

FIELDS = """run split catalog records bases short added_records added_bases targets cds gained lost
short_targets short_hits short_gained short_lost multi duplicate_cds chimera C D n
first_s warm_s cpu_s rss_bytes extract_s search_s save_cache_s post_s cached_s
indexed_first_s indexed_warm_s indexed_cpu_s indexed_rss_bytes indexed_search_s
fasta_sha256 recovered_sha256 short_sha256""".split()


def projected(hit, interval, feature):
    """Count bases aligned from this query interval into one same-strand BED span."""
    lo, hi, direction = interval
    chrom, a, b, strand = feature
    if hit.chrom != chrom or (direction == strand) != (hit.strand == "+"):
        return 0
    if hit.strand == "+":
        left, right = lo-hit.qstart, hi-hit.qstart
    else:
        left, right = hit.qend-hi, hit.qend-lo
    q, ref, overlap = 0, hit.start, 0
    for length, op in hit.ops:
        if op in "=X":
            overlap += max(0, min(length, right-q, b-ref) - max(0, left-q, a-ref))
        if op != "D":
            q += length
        if op != "I":
            ref += length
    return overlap


def attribution(dest, kind, gained, triggers, sets, occurrences):
    """Descriptive only. Require 80% of CDS bases within one triggering ORF on one PAF hit."""
    out = dest/"first"
    lengths = {k: v[0] for k,v in prior.r.fasta(out/(kind+".fa")).items()}
    hits, _ = prior.worker.pro.hits(out/(kind+".paf"), lengths)
    bed = defaultdict(list)
    for line in (dest/"cds.bed").read_text().splitlines():
        chrom, start, end, name, _, strand = line.split("\t")
        if name in gained:
            bed[name].append((chrom, int(start), int(end), strand))
    direct = set()
    for tx, q in triggers.items():
        for name in gained.intersection(sets["hits"].get(tx, [])):
            n = sum(b-a for _, a, b, _ in bed[name])
            if any(5*sum(projected(h, pos, f) for f in bed[name]) >= 4*n
                   for h in hits[tx] for pos in occurrences[q, tx]):
                direct.add(name)
    return sorted(direct)


def costs(kind, assembly, trials):
    if kind == "full":
        warm = assembly["warm"]
        return dict(first_s=assembly["first"]["seconds"], warm_s=warm["seconds"],
                    cpu_s=warm["cpu_seconds"], rss_bytes=warm["rss_bytes"])
    if kind not in ("swiss", "orf"):
        return {}
    keys = ["extract", "orf"] if kind == "orf" else ["extract", "search", "save_cache", "post"]
    first, warm = (trials[k]["times"] for k in ("first", "warm"))
    def total(times, field, prefix=""):
        return round(sum(times[prefix+k][field] for k in keys), 6)
    result = dict(first_s=total(first, "seconds"), warm_s=total(warm, "seconds"),
                  cpu_s=total(warm, "cpu_seconds"), rss_bytes=max(warm[k].get("rss_bytes", 0) for k in keys),
                  extract_s=warm["extract"]["seconds"], post_s=warm[keys[-1]]["seconds"])
    if kind == "swiss":
        result.update(search_s=warm["search"]["seconds"], save_cache_s=warm["save_cache"]["seconds"],
                      indexed_first_s=total(first, "seconds", "indexed_"),
                      indexed_warm_s=total(warm, "seconds", "indexed_"),
                      indexed_cpu_s=total(warm, "cpu_seconds", "indexed_"),
                      indexed_rss_bytes=max(warm["indexed_"+k].get("rss_bytes", 0) for k in keys),
                      indexed_search_s=warm["indexed_search"]["seconds"],
                      cached_s=round(warm["cached_extract"]["seconds"] + warm["cached_post"]["seconds"], 6))
    return result


def verify_scores(work, run):
    scores = read(work/run/"scores.json")
    sets = {}
    for kind, fa in files(work, run).items():
        row = scores[kind]
        for ext, key in ((".fa", "fasta"), (".sets.json", "sets"), (".paf", "genome_paf"),
                         (".summary", "summary"), (".markers", "marker")):
            require(sha(fa.with_suffix(ext)) == row[key+"_sha256"], "changed scoring file")
        sets[kind] = read(fa.with_suffix(".sets.json"))
        for field, key in (("recovered", "cds"), ("small", "short_hits")):
            ids = sets[kind][field]
            require(len(ids) == row[key] and ids == sorted(set(ids)) and
                    prior.plan.digest(prior.plan.encode(ids)) ==
                    row[("short" if field == "small" else field)+"_sha256"], "wrong score")
    return scores, sets


def measurements(work, run, meta):
    assembly, trials = validate(work, run, meta)
    scores, sets = verify_scores(work, run)
    dest = work/run
    out = dest/"first"
    occurrences = defaultdict(list)
    with (out/"occ.tsv").open() as stream:
        for q, tx, a, b, strand in csv.reader(stream, delimiter="\t"):
            occurrences[q, tx].append((int(a), int(b), strand))
    queries = {q for q,_ in occurrences}
    with (out/"hits.tsv").open() as stream:
        _, organisms = selector.support(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE), queries)
    genera = {q: {name.split()[0] for name in names} for q, names in organisms.items()}
    species = prior.panel.NAMES[run].replace("*", "")
    def matches(name):
        if "PCC 6803" in species:
            return name.startswith("Synechocystis ") and "PCC 6803" in name
        return name.split()[:2] == species.split()
    local = {q for q, names in organisms.items() if any(map(matches, names))}
    local_only = {q for q in local if all(map(matches, organisms[q]))}
    total, distinct, represented = map(int, (out/"counts.tsv").read_text().split())
    require(len(queries) == distinct-represented and total >= distinct, "peptide accounting")
    status = {k: read(out/(k+".json")) for k in MODES}
    require(all(s["distinct_queries"] == len(queries) for s in status.values())
            and status["swiss"]["eligible"] == len(genera), "search accounting")
    same = {q for q in genera if genus(run) in genera[q]}
    only = {q for q in same if len(genera[q]) == 1}
    chosen = set(status["swiss"]["triggers"].values())
    require(local <= same and local_only <= only and
            status["cross"]["eligible"] == len(genera)-len(only), "unexpected taxon mask")
    search = dict(occurrences=total, distinct=distinct, represented=represented, queries=len(queries),
                  supported=len(genera), same_genus=len(same), only_same_genus=len(only),
                  same_species=len(local), only_same_species=len(local_only),
                  triggers_same_species=len(chosen & local), triggers_only_same_species=len(chosen & local_only),
                  triggers_same_genus=len(chosen & same), triggers_only_same_genus=len(chosen & only),
                  files=trials["first"]["outputs"])
    rows, changes = [], {}
    for kind in CATALOGS:
        delta = prior.turnover(sets["rep"], sets[kind])
        gains = set(delta["recovered"]["gained"])
        if kind in MODES:
            triggers = status[kind].pop("triggers")
            require(not delta["recovered"]["lost"] and not delta["small"]["lost"]
                    and all(sets[kind]["hits"].get(k) == v for k,v in sets["rep"]["hits"].items())
                    and gains <= set(sets["full"]["recovered"]), "changed representative recovery")
            require(all((q, tx) in occurrences for tx,q in triggers.items()), "no such ORF")
            delta["trigger_overlap"] = attribution(dest, kind, gains, triggers, sets[kind], occurrences)
            delta["multi_added"] = sum(len(sets[kind]["hits"].get(tx, [])) >= 2 for tx in triggers)
        changes[kind] = delta
        row = dict(run=run, split="development" if run in RUNS[:2] else "held-out", catalog=kind,
                   **scores[kind], **costs(kind, assembly, trials))
        for key in ("records", "bases"):
            row["added_"+key] = row[key]-scores["rep"][key]
        for key in ("gained", "lost"):
            row[key] = len(delta["recovered"][key])
            row["short_"+key] = len(delta["small"][key])
        rows.append({k: row.get(k, "") for k in FIELDS})
    inputs = read(prior.PRIOR)["inputs"][run]
    public = {k: v for k,v in inputs.items() if k.endswith("sha256") or k == "references"}
    # Omit the assembly report itself. It may contain local paths.
    for sample in assembly.values():
        sample["storage"] = sample["stats"]["fragment_storage"]
        sample["non_time_sha256"] = prior.plan.digest(prior.plan.encode(sample.pop("stats")))
    info = dict(inputs=public, assembly=assembly, search=search, selection=status, scores=scores,
                timing={k: v["times"] for k,v in trials.items()}, changes_from_rep=changes)
    return rows, info


def report(work):
    meta = panel.verified(work)
    rows, samples = [], {}
    for run in RUNS:
        results, samples[run] = measurements(work, run, meta)
        rows.extend(results)
    table = work/(STEM+".tsv")
    with table.open("w") as stream:
        writer = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    scripts = code_hashes()
    scripts[STEM+"_report.py"] = sha(panel.BENCH/(STEM+"_report.py"))
    save(work/(STEM+".json"), dict(**meta, scripts=scripts, assembly_options=prior.OPTIONS,
         pairs=prior.plan.TARGET, seed=prior.plan.SEED, estimator=prior.p.ESTIMATOR,
         lineage=prior.p.BACTERIAL_DB._asdict(), search_options=selector.SEARCH,
         indexed_options=selector.INDEXED,
         tsv_sha256=sha(table), samples=samples))
    print(len(rows), "catalogs checked", sha(table))
