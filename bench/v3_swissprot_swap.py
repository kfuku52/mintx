"""Offline postassembly panel. See docs/v3_swissprot_swap.md."""
import argparse
import csv
from pathlib import Path
import sys

import v3_swissprot_study as study
import v3_swissprot_swap_select as select
from v3_swissprot_study_panel import BENCH, prior, read, require, save, sha, timed

STEM = "v3_swissprot_swap"
EVIDENCE = prior.p.EVIDENCE
OLD = EVIDENCE / "v3_swissprot_study.json"
HISTORY = EVIDENCE / "representative_selection.tsv"
BACTERIA = study.RUNS
EUK = tuple(prior.p.PANEL)[:6]
RUNS = (*BACTERIA, *EUK)
MODES = select.MODES
OPTIONS = study.selector.INDEXED
TRIALS = ("first", "warm")
INPUTS = ("full.fa", "rep.fa", "map.tsv", "report.tsv")
OUTPUTS = ("query.faa", "occ.tsv", "seeds.tsv", "hits.tsv",
           *(m+ext for m in MODES for ext in (".fa", ".json")))


def code(run):
    return 11 if run in BACTERIA else 6 if run == prior.p.CILIATE else 1


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(obj):
    return prior.plan.digest(prior.plan.encode(obj))


def historical(run):
    return {r["product"]: r for r in table(HISTORY) if r["run"] == run and r["tag"] == "base"}


def assembly(work, run):
    base = work / run / "base"
    if run in BACTERIA:
        data = study.panel.checked(work, run)
        old = read(OLD)["samples"][run]["assembly"]["first"]
        first = data["first"]
        require(all(v == old["outputs"][k] for k, v in first["outputs"].items() if k != "report.tsv")
                and digest(first["stats"]) == old["non_time_sha256"], "0.7.1 baseline mismatch")
        return {trial: {k: v for k, v in result.items() if k != "stats"}
                for trial, result in data.items()}
    history = historical(run)
    stats = dict(csv.reader((base / "report.tsv").read_text().splitlines(), delimiter="\t"))
    require(stats["input_records"] == "10000000" and stats["organism"] == "eukaryote"
            and stats["threads"] == "4" and stats["genetic_code"] == str(code(run))
            and stats["orf_starts"] == "atg" and stats["output_bases"] == history["full"]["bases"]
            and stats["output_records"] == history["full"]["records"]
            and stats["representative_records"] == history["rep"]["records"], "historical report")
    full, rep, _ = select.catalogs(base)
    for kind, records in (("full", full), ("rep", rep)):
        row = history[kind]
        require(len(records) == int(row["records"]) and sha(base / (kind+".fa")) == row["sha256"]
                and sum(v[0] for v in records.values()) == int(row["bases"]), "historical catalog")
    return dict(version="0.6.0", outputs={k: sha(base/k) for k in INPUTS})


def methods(work):
    names = [STEM+ext for ext in (".rs", "_select.py", ".py", "_cds.py", "_score.py")]
    return dict(source={name: sha(BENCH/name) for name in names}, extractor=sha(work/"extract"),
                helpers=study.code_hashes(), search=OPTIONS, history=sha(HISTORY), previous=sha(OLD))


def paths(work, run):
    return {m: work/run/("first" if m in MODES else "base")/(m+".fa")
            for m in ("full", "rep", *MODES)}


def trial(work, run, name):
    dest = work/run
    base, out = dest/"base", dest/name
    out.mkdir()
    times = dict(extract=timed([work/"extract", code(run), base/"full.fa", base/"map.tsv", out]))
    times["search"] = timed([work/"diamond", *OPTIONS, "--db", work/"swiss.dmnd",
                             "--query", out/"query.faa", "--out", out/"hits.tsv", "--tmpdir", out])
    for mode in (MODES if name == "first" else reversed(MODES)):
        times[mode] = timed([sys.executable, "-BS", select.__file__, base, out, mode])
    info = dict(times=times, methods=methods(work), inputs={k: sha(base/k) for k in INPUTS},
                outputs={k: sha(out/k) for k in OUTPUTS})
    save(out/"trial.json", info)
    print(run, name, {k: round(t["seconds"], 2) for k, t in times.items()},
          [len(read(out/(m+".json"))["swaps"]) for m in MODES], flush=True)
    return info


def validate(work, run):
    full, rep, groups = select.catalogs(work/run/"base")
    trials = {t: read(work/run/t/"trial.json") for t in TRIALS}
    outputs = trials["first"]["outputs"]
    for name, result in trials.items():
        folder = work/run/name
        require(result["methods"] == methods(work)
                and result["inputs"] == {k: sha(work/run/"base"/k) for k in INPUTS}
                and outputs == result["outputs"] == {k: sha(folder/k) for k in OUTPUTS},
                "changed or nonrepeatable results")
    for m in MODES:
        fa = paths(work, run)[m]
        selection = read(fa.with_suffix(".json"))
        select.validate(full, rep, groups, study.selector.catalog(fa), selection["swaps"])
        require({d["old"]: d["new"] for d in selection["decisions"]} == selection["swaps"]
                and all(d["gain"] for d in selection["decisions"]), "decision trace")
    return trials


def freeze(work):
    meta = study.panel.verified(work)
    lock = dict(methods=methods(work), tools=meta["tools"], samples={})
    for run in RUNS:
        trials = validate(work, run)
        lock["samples"][run] = dict(assembly=assembly(work, run), trials=digest(trials))
    save(work/"freeze.json", lock)


def check(work, run):
    lock = read(work/"freeze.json")
    require(lock["methods"] == methods(work) and lock["tools"] == read(work/"build.json")["tools"],
            "methods changed since freeze")
    saved = lock["samples"][run]
    trials = validate(work, run)
    require(saved["assembly"] == assembly(work, run) and saved["trials"] == digest(trials),
            "catalog changed since freeze")
    return trials


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("select", "freeze", "score", "report"))
    ap.add_argument("work", type=Path)
    ap.add_argument("--run", choices=RUNS)
    args = ap.parse_args()
    work = args.work.resolve(strict=True)
    require(work.is_dir() and not work.is_relative_to(prior.plan.ROOT)
            and not work.stat().st_mode & 0o077, "private scratch outside repository required")
    require(not args.run or args.stage in ("select", "score"), "panel stage")
    study.panel.verified(work)
    if args.stage == "freeze":
        require(not (work/"freeze.json").exists(), "panel already locked")
        freeze(work)
    elif args.stage == "report":
        from v3_swissprot_swap_report import report
        report(work)
    else:
        for run in ([args.run] if args.run else RUNS):
            if args.stage == "select":
                assembly(work, run)
                for name in TRIALS:
                    trial(work, run, name)
                validate(work, run)
            else:
                from v3_swissprot_swap_score import score
                check(work, run)
                score(work, run)


if __name__ == "__main__":
    main()
