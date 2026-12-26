"""Offline hybrid representative experiment. See docs/v3_swissprot_hybrid.md."""
import argparse
from pathlib import Path
import sys

import v3_swissprot_hybrid_select as policy
import v3_swissprot_swap as swap
import v3_swissprot_swap_score as scorer
from v3_swissprot_swap import (BACTERIA, BENCH, INPUTS, RUNS, TRIALS, code, digest, prior,
                               read, require, save, sha, study, timed)

STEM = "v3_swissprot_hybrid"
PREVIOUS = swap.EVIDENCE/"v3_swissprot_swap.json"
PIN = "a9be37e6ae62a33fefdd09cbc65a3e9f31158eda6cfcdfd7ca7f19e027892f31"
CONTROLS = ("full", "rep", "orf", "balanced")
MODES = (*CONTROLS[2:], *policy.MODES)
BROAD = ("query.faa", "occ.tsv", "seeds.tsv", "hits.tsv",
         *(m+ext for m in CONTROLS[2:] for ext in (".fa", ".json")))
OUTPUTS = (*BROAD, "plan.json", "reduced/query.faa", "reduced/hits.tsv",
           *(m+ext for m in policy.MODES for ext in (".fa", ".json")))


def methods(work):
    old = swap.methods(work)
    pinned = read(PREVIOUS)["freeze"]["methods"]
    require(all(old[k] == v for k, v in pinned.items() if k != "extractor"), "changed frozen methods")
    names = (STEM+".py", STEM+"_select.py", "v3_swissprot_swap_short.py", "v3_swissprot_swap_report.py")
    return dict(original=old, sources={k: sha(BENCH/k) for k in names}, comparison=PIN)


def paths(work, run):
    return {m: work/run/("first" if m in MODES else "base")/(m+".fa")
            for m in (*CONTROLS, *policy.MODES)}


def search(work, folder):
    query, hits = folder/"query.faa", folder/"hits.tsv"
    if not query.stat().st_size:
        hits.touch(exist_ok=False)
        return None
    return timed([work/"diamond", *swap.OPTIONS, "--db", work/"swiss.dmnd",
                  "--query", query, "--out", hits, "--tmpdir", folder])


def trial(work, run, name):
    base, out = work/run/"base", work/run/name
    (out/"reduced").mkdir(parents=True)
    times = dict(extract=timed([work/"extract", code(run), base/"full.fa", base/"map.tsv", out]))
    order = MODES if name == "first" else reversed(MODES)
    custom = [sys.executable, "-BS", policy.__file__, base, out]
    for mode in order:
        if mode in policy.MODES and "plan" not in times:
            times["plan"] = timed([*custom, "plan"])
        if mode == "hybrid":
            times["reduce"] = timed([*custom, "reduce"])
            times["reduced"] = search(work, out/"reduced")
        if mode == "balanced":
            times["broad"] = search(work, out)
        script = policy if mode in policy.MODES else swap.select
        times[mode] = timed([sys.executable, "-BS", script.__file__, base, out, mode])
    save(out/"trial.json", dict(times=times, methods=methods(work),
                                inputs={k: sha(base/k) for k in INPUTS},
                                outputs={k: sha(out/k) for k in OUTPUTS}))
    print(run, name, {k: round(t["seconds"], 2) for k, t in times.items() if t}, flush=True)


def verify_queries(out, plan):
    ids = policy.requests(plan)
    broad = policy.variable(out)
    reduced = out/"reduced"
    require((reduced/"query.faa").read_bytes() == b"".join(b">"+broad[q][1] for q in sorted(ids))
            and plan["lengths"] == {str(q): broad[q][0] for q in ids}, "wrong reduced queries")
    require(ids or not (reduced/"hits.tsv").stat().st_size, "unexpected hits")
    return len(broad), len(ids)


def validate(work, run):
    dest = work/run
    assembly = swap.assembly(work, run)
    old = read(PREVIOUS)["samples"][run]["trials"]["first"]
    trials = {name: read(dest/name/"trial.json") for name in TRIALS}
    outputs = trials["first"]["outputs"]
    inputs = {k: sha(dest/"base"/k) for k in INPUTS}
    require(all(inputs[k] == old["inputs"][k] for k in INPUTS
                if run not in BACTERIA or k != "report.tsv"), "baseline inputs")
    require(all(outputs[k] == old["outputs"][k] for k in BROAD), "changed controls")
    current = methods(work)
    for name, trial_data in trials.items():
        require(trial_data["inputs"] == inputs and trial_data["methods"] == current
                and outputs == trial_data["outputs"] == {k: sha(dest/name/k) for k in OUTPUTS},
                "changed or nonrepeatable selection")
    out = dest/"first"
    full, rep, groups = swap.select.catalogs(dest/"base")
    plan = read(out/"plan.json")
    broad, reduced = verify_queries(out, plan)
    require(0 <= reduced < broad and all(bool(t["times"]["reduced"]) == bool(reduced)
                                         for t in trials.values()), "search scope")
    best = policy.supported(out, plan)
    for mode, fa in paths(work, run).items():
        if mode in MODES:
            result = read(fa.with_suffix(".json"))
            swap.select.validate(full, rep, groups, policy.catalog(fa), result["swaps"])
            if mode in policy.MODES:
                require(result == policy.decide(plan, mode, best if mode == "hybrid" else {}),
                        "shortlist replay")
    return dict(assembly=digest(assembly), trials=digest(trials), broad=broad, reduced=reduced)


def check(work, run):
    lock = read(work/"freeze.json")
    require(set(lock["samples"]) == set(RUNS) and lock["build"] == sha(work/"build.json")
            and lock["methods"] == methods(work)
            and lock["samples"][run] == validate(work, run), "changed since freeze")
    return lock["samples"][run]


def score(work, run):
    dest = work/run
    catalogs = paths(work, run)
    full = catalogs["full"]
    previous = read(PREVIOUS)["samples"][run]
    if run in BACTERIA:
        db = prior.lineage(work)
        data = read(dest/"input.json")
        meta = dict(references=data["refs"], raw_sha256=[m["sha256"] for m in data["qc"]["raw"]],
                    mates_sha256=data["qc"]["samples"][str(prior.plan.TARGET)]["sha256"],
                    eligible_sha256=data["expression"]["eligible_sha256"],
                    qc_receipt_sha256=data["receipt"], command_sha256=data["commands"])
        rows = {m: study.panel.score(work, run, db, fa) for m, fa in catalogs.items()}
    else:
        db = scorer.lineage(work)
        eligible, spans, meta = scorer.cds.targets(dest, run)
        scorer.align(work, dest, full)
        lengths = {k: len(s) for k, _, s in prior.worker.ev.read_fasta(full)}
        paf = full.with_suffix(".cds.paf")
        found = scorer.cds.witnesses(paf, spans, lengths)
        meta.update(cds_paf_sha256=sha(paf), historical_targets=int(swap.historical(run)["rep"]["eligible"]))
        rows = {m: scorer.euk_score(work, run, db, fa, full, eligible, spans, found)
                for m, fa in catalogs.items()}
    save(dest/"scores.json", dict(inputs=meta, scores=rows, freeze_sha256=sha(work/"freeze.json")))
    require(meta == previous["inputs"], "changed evaluation inputs")
    for mode in CONTROLS:
        require(rows[mode] == previous["scores"][mode], f"{run} {mode} scores or hashes")
    print(run, "verified controls", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("select", "freeze", "score", "report"))
    parser.add_argument("work", type=Path)
    parser.add_argument("--run", choices=RUNS)
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(work.is_dir() and not work.is_relative_to(prior.plan.ROOT)
            and not work.stat().st_mode & 0o077, "private scratch outside project")
    require(sha(PREVIOUS) == PIN, "changed comparison")
    require(not args.run or args.stage in ("select", "score"), "panel stage")
    study.panel.verified(work)
    lock = work/"freeze.json"
    if args.stage == "report":
        from v3_swissprot_hybrid_report import report
        report(work)
    elif args.stage == "freeze":
        require(not lock.exists(), "already frozen")
        save(lock, dict(build=sha(work/"build.json"), methods=methods(work),
                        samples={run: validate(work, run) for run in RUNS}))
    else:
        for run in ([args.run] if args.run else RUNS):
            if args.stage == "select":
                require(not lock.exists(), "already frozen")
                swap.assembly(work, run)
                for name in TRIALS:
                    trial(work, run, name)
            else:
                check(work, run)
                score(work, run)


if __name__ == "__main__":
    main()
