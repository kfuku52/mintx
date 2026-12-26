"""Opt-in offline Swiss-Prot experiment. See docs/v3_swissprot_study.md."""
import argparse
import csv
from pathlib import Path
import sys
import time

import v3_swissprot_study_panel as panel
import v3_swissprot_study_select as selector
from v3_swissprot_study_panel import BENCH, RUNS, prior, read, require, save, sha, timed

STEM = "v3_swissprot_study"
SELECT = BENCH/(STEM+"_select.py")
MODES = selector.MODES
CATALOGS = ("full", "rep", *MODES)
SEARCH_FILES = ("query.faa", "occ.tsv", "counts.tsv", "hits.tsv", "tools.json", "cache.json")


def code_hashes():
    return {STEM+ext: sha(BENCH/(STEM+ext)) for ext in
            (".py", ".rs", "_select.py", "_panel.py")}


def genus(run):
    return prior.panel.NAMES[run].replace("*", "").split()[0]


def extractor(work, base, out):
    return [work/"orfs", base/"full.fa", base/"rep.fa", *(out/k for k in SEARCH_FILES[:3])]


def search_trial(work, base, out, tools, indexed):
    mode = "indexed" if indexed else "swiss"
    options = selector.INDEXED if indexed else selector.SEARCH
    prefix = "indexed_" if indexed else ""
    if indexed:
        out.mkdir()
    save(out/"tools.json", tools)
    query, hits = out/"query.faa", out/"hits.tsv"
    times = dict(extract=timed(extractor(work, base, out)))
    require(query.stat().st_size > 0, "expected novel peptides on this panel")
    times["search"] = timed([work/"diamond", *options, "--db", work/"swiss.dmnd",
                             "--query", query, "--out", hits, "--tmpdir", out])
    start = time.monotonic()
    cpu = time.process_time()
    save(out/"cache.json", selector.cache_key(out, tools, options))
    times["save_cache"] = dict(seconds=round(time.monotonic()-start, 6),
                               cpu_seconds=round(time.process_time()-cpu, 6))
    times["post"] = timed([sys.executable, "-BS", SELECT, base, out, mode])
    return {prefix+k: v for k,v in times.items()}


def select(work, run, warm):
    """Run both engines in reversed order on repeat. Time hit reuse separately."""
    tools = panel.verified(work)["tools"]
    prior.checked(work, run, "base")
    base = work/run/"base"
    out = work/run/("warm" if warm else "first")
    start_code = code_hashes()
    out.mkdir()
    indexed = out/"indexed"
    times = {}
    for fast in (warm, not warm):
        times.update(search_trial(work, base, indexed if fast else out, tools, fast))
    for filename in (*SEARCH_FILES[:3], "swiss.fa", "swiss.json"):
        require(sha(out/filename) == sha(indexed/filename.replace("swiss", "indexed")),
                "query-indexed result differs")
    command = [sys.executable, "-BS", SELECT, base, out]
    times["orf"] = timed([*command, "orf"])
    replay = [out/k for k in (*SEARCH_FILES[:3], "swiss.json", "swiss.fa")]
    expected = list(map(sha, replay))
    times["cached_extract"] = timed(extractor(work, base, out))
    times["cached_post"] = timed([*command, "swiss"])
    require(expected == list(map(sha, replay)), "changed cached result")
    times["matched"] = timed([*command, "matched"])
    times["cross"] = timed([*command, "cross", genus(run)])
    outputs = {k: sha(out/k) for k in (*SEARCH_FILES, *(m+e for m in MODES for e in (".fa", ".json")))}
    outputs.update({"indexed/"+k: sha(indexed/k) for k in (*SEARCH_FILES, "indexed.fa", "indexed.json")})
    require(code_hashes() == start_code, "changed experiment code")
    if warm:
        first = read(work/run/"first/trial.json")
        require(first["outputs"] == outputs and first["code"] == start_code, "nonrepeatable selection")
    save(out/"trial.json", dict(outputs=outputs, times=times, code=start_code))
    print(run, out.name, (out/"counts.tsv").read_text().strip(), read(out/"swiss.json")["added_records"],
          {k: round(v["seconds"], 3) for k,v in times.items()}, flush=True)


def files(work, run):
    return {kind: work/run/("base" if kind in ("full", "rep") else "first")/(kind+".fa")
            for kind in CATALOGS}


def validate_subset(full, rep, augmented, summary):
    """Require exact original records, in order. No changes even to FASTA headers."""
    added = set(augmented)-rep.keys()
    require(rep.keys() <= augmented.keys() <= full.keys() and
            list(augmented) == [k for k in full if k in augmented] and
            all(full[k] == v for k,v in augmented.items()) and
            all(full[k] == v for k,v in rep.items()), "changed catalog or representative")
    n, bases = summary["limits"]
    require(added == summary["triggers"].keys() and len(added) == summary["added_records"] <= n
            and sum(full[k][0] for k in added) == summary["added_bases"] <= bases
            and n <= len(rep)//50 and bases <= sum(v[0] for v in rep.values())//50, "bad additions")


def validate(work, run, meta):
    assembly = panel.checked(work, run)
    dest = work/run
    out = dest/"first"
    trials = {k: read(dest/k/"trial.json") for k in ("first", "warm")}
    for k, trial in trials.items():
        require(trial["code"] == code_hashes() and trial["outputs"] == trials["first"]["outputs"]
                and all(sha(dest/k/name) == digest for name, digest in trial["outputs"].items()),
                "changed postassembly results")
        selector.check_cache(dest/k, meta["tools"])
        selector.check_cache(dest/k/"indexed", meta["tools"], selector.INDEXED)
    paths = files(work, run)
    full, rep = (prior.r.fasta(paths[k]) for k in ("full", "rep"))
    stats = assembly["first"]["stats"]
    require(len(full) == int(stats["output_records"]) and len(rep) == int(stats["representative_records"])
            and sum(v[0] for v in full.values()) == int(stats["output_bases"]), "report counts")
    for mode in MODES:
        validate_subset(full, rep, prior.r.fasta(paths[mode]), read(out/(mode+".json")))
    return assembly, trials


def score(work, run):
    meta = panel.verified(work)
    validate(work, run, meta)
    db = prior.lineage(work)
    results = {kind: panel.score(work, run, db, fa) for kind,fa in files(work, run).items()}
    require(panel.tools(work) == meta["tools"], "scoring tools changed")
    save(work/run/"scores.json", results)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("build", "assemble", "select", "score", "report"))
    ap.add_argument("work", type=Path)
    ap.add_argument("--run", choices=RUNS)
    ap.add_argument("--diamond", type=Path)
    ap.add_argument("--swiss", type=Path)
    args = ap.parse_args()
    work = args.work.resolve(strict=True)
    require(work.is_dir() and not work.is_relative_to(prior.plan.ROOT)
            and not (work.stat().st_mode & 0o077), "use private scratch outside the repository")
    if args.stage == "build":
        require(args.diamond and args.swiss and not (work/"build.json").exists(), "need tools and fresh build")
        panel.build(work, args.diamond, args.swiss)
    elif args.stage == "report":
        from v3_swissprot_study_report import report
        report(work)
    else:
        for run in ([args.run] if args.run else RUNS):
            if args.stage == "score":
                score(work, run)
            else:
                action = panel.assemble if args.stage == "assemble" else select
                for repeat in (False, True):
                    action(work, run, repeat)


if __name__ == "__main__":
    main()
