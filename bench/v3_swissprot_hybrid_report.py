"""Verify measured files, then export portable tables without sequences or alignments."""
from collections import Counter
import csv

import v3_swissprot_swap_report as previous
import v3_swissprot_swap_select as original
from v3_swissprot_swap_short import changes
from v3_swissprot_hybrid import (BACTERIA, BENCH, CONTROLS, MODES, PREVIOUS, RUNS, STEM, TRIALS,
                                 check, code, paths, policy, prior, read, require, save, sha)

FIELDS = [*previous.FIELDS, "species", "queries", "qualifying", "plan_s", "reduce_s",
          "first_cpu_s", "first_search_s", "short_duplicate_cds", "short_duplicate_gained",
          "short_duplicate_lost", "sets_sha256"]


def costs(mode, times):
    if mode not in MODES:
        return {}
    keys = ["extract", mode]
    if mode in policy.MODES:
        keys.append("plan")
    if mode == "hybrid":
        keys.extend(("reduce", "reduced"))
    if mode == "balanced":
        keys.append("broad")

    def total(name, field):
        return round(sum(times[name][k][field] for k in keys if times[name][k]), 6)

    def seconds(stage, trial="warm"):
        return times[trial][stage]["seconds"] if stage in keys and times[trial][stage] else 0

    search = "reduced" if mode == "hybrid" else "broad"
    return dict(first_s=total("first", "seconds"), warm_s=total("warm", "seconds"),
                first_cpu_s=total("first", "cpu_seconds"), cpu_s=total("warm", "cpu_seconds"),
                rss_bytes=max(times["warm"][k]["rss_bytes"] for k in keys if times["warm"][k]),
                extract_s=seconds("extract"), plan_s=seconds("plan"), reduce_s=seconds("reduce"),
                first_search_s=seconds(search, "first"), search_s=seconds(search), post_s=seconds(mode))


def sample(work, run, species):
    counts = check(work, run)
    dest = work/run
    old = read(PREVIOUS)["samples"][run]
    scored = read(dest/"scores.json")
    metrics, meta = scored["scores"], scored["inputs"]
    require(scored["freeze_sha256"] == sha(work/"freeze.json") and meta == old["inputs"]
            and all(metrics[k] == old["scores"][k] for k in CONTROLS), "score provenance or controls")
    require(sha(dest/"eligible.json") == meta["eligible_sha256"]
            and all(sha(dest/k) == h for k, h in meta["references"].items()), "evaluation files")
    bacterial = run in BACTERIA
    if not bacterial:
        require(sha(dest/"quant.sf") == meta["quant_sha256"] and sha(dest/"spans.json") == meta["spans_sha256"]
                and sha(dest/"base/full.cds.paf") == meta["cds_paf_sha256"], "coding inputs")
        spans = read(dest/"spans.json")

    trials = {name: read(dest/name/"trial.json") for name in TRIALS}
    times = {name: trial["times"] for name, trial in trials.items()}
    catalogs = paths(work, run)
    sets = {m: previous.checked_sets(f, metrics[m], bacterial) for m, f in catalogs.items()}
    full = sets["full"]["hits"]
    turnover, rows = {}, []
    for mode, path in catalogs.items():
        detail = sets[mode]
        result = metrics[mode]
        if mode != "full":
            require(detail["hits"] == {k: full[k] for k in prior.r.fasta(path) if k in full},
                    "inconsistent full witnesses")
        delta = changes(sets["rep"], detail)
        if mode in MODES:
            turnover[mode] = delta
        dup = previous.duplicates(detail)
        require(len(dup) == result["duplicate_cds"], "duplicate count")
        row = dict(run=run, species=species, panel="bacteria" if bacterial else "eukaryotes",
                   code=code(run), catalog=mode, short_duplicate_cds=len(dup.intersection(detail["small"])),
                   **result, **costs(mode, times))
        if mode != "full":
            row.update(swaps=0, queries=0, qualifying=0)
        if mode in MODES:
            choices = read(path.with_suffix(".json"))
            row.update(swaps=len(choices["swaps"]), qualifying=choices["qualifying"])
            if mode in ("balanced", "hybrid"):
                row["queries"] = counts["broad" if mode == "balanced" else "reduced"]
        for prefix, key in (("", "recovered"), ("short_", "small"), ("duplicate_", "duplicate"),
                            ("short_duplicate_", "short_duplicate")):
            for field in ("gained", "lost"):
                row[prefix+field] = len(delta[key][field])
        for key in ("bases", "C", "D", "duplicate_cds"):
            row["delta_"+key] = result[key]-metrics["rep"][key]
        if not bacterial:
            row.update(previous.gene_counts(detail["hits"], spans))
        rows.append({k: row.get(k, "") for k in FIELDS})

    plan = read(dest/"first/plan.json")
    review = read(dest/"first/hybrid.json")["review"]
    drivers = {q for p in plan["proposals"] if not p["confident"] for q in p["drivers"]}
    # Post-score audit only. Compare qualifying ranks and subjects on the
    # common queries, including absence of support in either direction.
    lengths = {q: size for q, (size, _) in policy.variable(dest/"first").items()}
    broad = original.supported(dest/"first", lengths)
    reduced = policy.supported(dest/"first", plan)
    differences = sum(broad.get(q) != reduced.get(q) for q in policy.requests(plan))
    funnel = dict(eligible=plan["eligible"], shortlisted=len(plan["proposals"]), uncertain=len(review),
                  drivers=len(drivers), competitors=counts["reduced"]-len(drivers),
                  decisions=Counter(x["reason"] for x in review), changed_top_hits=differences)
    return rows, dict(inputs=meta, scores_sha256=sha(dest/"scores.json"), selection=funnel,
                      outputs=trials["first"]["outputs"], times=times, changes_from_rep=turnover)


def totals(rows):
    fields = """records bases swaps queries targets cds gained lost short_targets short_hits short_gained
                short_lost duplicate_cds duplicate_gained duplicate_lost short_duplicate_cds
                short_duplicate_gained short_duplicate_lost C D n chimera rna_targets bi90 bi95
                genes genes_recovered duplicate_genes first_s warm_s cpu_s search_s""".split()
    return {key: round(sum(r[key] for r in rows), 6) for key in fields if rows[0][key] != ""}


def report(work):
    index = work/prior.panel.INDEX.with_name(f"local-{prior.p.LINEAGE_SHA}.idx")
    require(sha(index) == read(PREVIOUS)["eukaryotic_index_sha256"], "changed eukaryotic index")
    names = {s["run"]: s["name"] for s in read(prior.plan.ROOT/prior.plan.REFERENCES)["samples"]}
    rows, samples = [], {}
    for run in RUNS:
        values, samples[run] = sample(work, run, names[run])
        rows.extend(values)
    panels = {p: {m: totals([r for r in rows if r["panel"] == p and r["catalog"] == m])
                  for m in (*CONTROLS, *policy.MODES)} for p in ("bacteria", "eukaryotes")}
    path = work/(STEM+".tsv")
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    save(work/(STEM+".json"), dict(snapshot="7ae7cfad", comparison_sha256=sha(PREVIOUS),
         tsv_sha256=sha(path), report_sha256=sha(BENCH/(STEM+"_report.py")),
         build=read(work/"build.json"), freeze=read(work/"freeze.json"), freeze_sha256=sha(work/"freeze.json"),
         eukaryotic_lineage_sha256=prior.p.LINEAGE_SHA, eukaryotic_index_sha256=sha(index),
         panels=panels, samples=samples))
    print(len(rows), "verified rows", sha(path))
