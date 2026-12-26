"""Exploratory nested vetoes on frozen hybrid swaps. No additional searches."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import sys

import v3_swissprot_hybrid as hybrid
import v3_swissprot_hybrid_report as report
from v3_swissprot_hybrid import (BACTERIA, RUNS, TRIALS, digest, prior, read, require,
                                 save, scorer, sha, study, timed)
from v3_swissprot_swap import select

ARMS = ("guard", "guard+length")
BASES = ("rep", "hybrid")
STEM = hybrid.STEM + "_guard"
RC = bytes.maketrans(b"ACGT", b"TGCA")


def vetoes(full, groups, swaps, rows):
    """Index every potential survivor by ORF length, retaining individual occurrences."""
    pool = set(groups.values()) | set(swaps.values())
    by_size, calls = defaultdict(list), defaultdict(list)
    for tx, q, lo, hi, strand in rows:
        a, b = int(lo), int(hi)
        require(0 <= a < b <= full[tx][0] and (b-a) % 3 == 0 and strand in ("+", "-"),
                "invalid ORF interval")
        if tx in pool and b-a >= 180:
            hit = (tx, q, a, b, strand)
            by_size[b-a].append(hit)
            calls[tx].append(hit)

    def coding(hit):
        tx, _, a, b, strand = hit
        dna = full[tx][1].partition(b"\n")[2].replace(b"\n", b"")[a:b]
        return dna if strand == "+" else dna.translate(RC)[::-1]

    def conflict(old, new):
        original = {hit[1] for hit in calls[old]}
        drivers = [hit for hit in calls[new] if hit[1] not in original]
        require(drivers, "hybrid swap without added driver")
        for driver in drivers:
            dna = coding(driver)
            for other in by_size[len(dna)]:
                if groups[other[0]] != old:
                    mismatches = sum(x != y for x, y in zip(dna, coding(other), strict=True))
                    if 20*mismatches <= len(dna):
                        return dict(driver=driver, other=other, mismatches=mismatches)

    return {old: match for old, new in swaps.items() if (match := conflict(old, new))}


def filter_swaps(full, groups, swaps, rows, arm):
    require(arm in ARMS, "unknown filter")
    conflicts = vetoes(full, groups, swaps, rows)
    kept = {k: v for k, v in swaps.items() if k not in conflicts}
    length = []
    if arm == "guard+length":
        for old, new in list(kept.items()):
            a, b = full[old][0], full[new][0]
            if 100*min(a, b) < 95*max(a, b):
                length.append(old)
                del kept[old]
    return dict(swaps=kept, conflicts=conflicts, length=length)


def trial(dest, path):
    full, rep, groups = select.catalogs(dest/"base")
    first = dest/"first"
    swaps = read(first/"hybrid.json")["swaps"]
    select.validate(full, rep, groups, hybrid.policy.catalog(first/"hybrid.fa"), swaps)
    with (first/"occ.tsv").open() as stream:
        result = filter_swaps(full, groups, swaps, csv.reader(stream, delimiter="\t"), path.stem)
    kept = result["swaps"]
    with path.open("xb") as out:
        for tx, (_, raw) in full.items():
            if kept.get(groups[tx], groups[tx]) == tx:
                out.write(b">" + raw)
    select.validate(full, rep, groups, hybrid.policy.catalog(path), kept)
    save(path.with_suffix(".json"), result)


def check_outputs(dest, folder):
    full, rep, groups = select.catalogs(dest/"base")
    previous = read(dest/"first/hybrid.json")["swaps"]
    outputs = {}
    for arm in ARMS:
        path = folder/"first"/(arm+".fa")
        result = read(path.with_suffix(".json"))
        kept = result["swaps"]
        require(kept.items() <= previous.items(), "non-nested swaps")
        if arm == "guard":
            conflicts = result["conflicts"]
            require(not result["length"] and conflicts.keys() == previous.keys()-kept.keys(),
                    "conflict accounting")
        else:
            require(result["conflicts"] == conflicts and set(result["length"]) == previous.keys()-kept.keys(),
                    "length accounting")
        previous = kept
        for name in TRIALS:
            fa = folder/name/path.name
            select.validate(full, rep, groups, hybrid.policy.catalog(fa), kept)
            for f in (fa, fa.with_suffix(".json")):
                value = sha(f)
                require(outputs.setdefault(f.name, value) == value, "nonrepeatable filter")
    return outputs


def freeze(work, root, methods):
    for run in RUNS:
        hybrid.check(work, run)
    root.mkdir()
    samples = {}
    for run in RUNS:
        folder = root/run
        times = {}
        for name in TRIALS:
            out = folder/name
            out.mkdir(parents=True)
            order = ARMS if name == "first" else reversed(ARMS)
            times[name] = {arm: timed([sys.executable, "-BS", __file__, arm, work, run, name])
                           for arm in order}
        samples[run] = dict(outputs=check_outputs(work/run, folder), times=times)
        print(run, "repeated", flush=True)
    save(root/"freeze.json", dict(methods=methods, samples=samples))


def verify(work, root, methods):
    lock = read(root/"freeze.json")
    require(lock["methods"] == methods and set(lock["samples"]) == set(RUNS), "guard freeze")
    primary = read(work/(hybrid.STEM+".json"))
    index = work/prior.panel.INDEX.with_name(f"local-{prior.p.LINEAGE_SHA}.idx")
    require(sha(index) == read(hybrid.PREVIOUS)["eukaryotic_index_sha256"], "eukaryotic index")
    require(primary["freeze_sha256"] == methods["primary"] and primary["freeze"] == read(work/"freeze.json")
            and primary["freeze"]["methods"] == hybrid.methods(work)
            and primary["freeze"]["build"] == sha(work/"build.json"), "primary freeze")
    for run, sample in lock["samples"].items():
        dest = work/run
        trials = {name: read(dest/name/"trial.json") for name in TRIALS}
        first = trials["first"]
        require(digest(trials) == primary["freeze"]["samples"][run]["trials"] and
                all(sha(dest/"base"/k) == v for k, v in first["inputs"].items()) and
                all(sha(dest/"first"/k) == first["outputs"][k]
                    for k in ("hybrid.fa", "hybrid.json", "occ.tsv")), "changed hybrid inputs")
        require(sample["outputs"] == check_outputs(dest, root/run), "changed guard outputs")
        meta = primary["samples"][run]
        require(sha(dest/"scores.json") == meta["scores_sha256"] and
                meta["times"] == {name: t["times"] for name, t in trials.items()}, "primary scores or times")
        inputs = meta["inputs"]
        require(inputs == read(hybrid.PREVIOUS)["samples"][run]["inputs"]
                and sha(dest/"eligible.json") == inputs["eligible_sha256"]
                and all(sha(dest/k) == v for k, v in inputs["references"].items()), "targets")
        if run not in BACTERIA:
            require(sha(dest/"quant.sf") == inputs["quant_sha256"] and
                    sha(dest/"spans.json") == inputs["spans_sha256"] and
                    sha(dest/"base/full.cds.paf") == inputs["cds_paf_sha256"], "CDS inputs")
        report.previous.checked_sets(dest/"base/full.fa", read(dest/"scores.json")["scores"]["full"],
                                     run in BACTERIA)
    return lock, primary


def score(work, root):
    db = prior.lineage(work)
    euk = scorer.lineage(work)
    for run in RUNS:
        dest, folder = work/run, root/run
        require(not (folder/"scores.json").exists(), "already scored")
        paths = {arm: folder/"first"/(arm+".fa") for arm in ARMS}
        if run in BACTERIA:
            rows = {m: study.panel.score(work, run, db, fa) for m, fa in paths.items()}
        else:
            full = dest/"base/full.fa"
            eligible, spans = set(read(dest/"eligible.json")), read(dest/"spans.json")
            lengths = {k: n for k, (n, _) in hybrid.policy.catalog(full).items()}
            found = scorer.cds.witnesses(full.with_suffix(".cds.paf"), spans, lengths)
            rows = {m: scorer.euk_score(work, run, euk, fa, full, eligible, spans, found)
                    for m, fa in paths.items()}
        save(folder/"scores.json", dict(freeze_sha256=sha(root/"freeze.json"), scores=rows))
        print(run, "scored", flush=True)


def costs(times, extra, mode):
    base = report.costs("hybrid", times) if mode != "rep" else {}
    result = {}
    for name in TRIALS:
        stage = extra[name][mode] if mode in ARMS else {}
        cpu = "first_cpu_s" if name == "first" else "cpu_s"
        result[name+"_filter_s"] = stage.get("seconds", 0)
        result[name+"_s"] = round(base.get(name+"_s", 0) + stage.get("seconds", 0), 6)
        result[name+"_cpu_s"] = round(base.get(cpu, 0) + stage.get("cpu_seconds", 0), 6)
    return result


def summarize(work, root, lock, primary):
    names = {s["run"]: s["name"] for s in read(prior.plan.ROOT/prior.plan.REFERENCES)["samples"]}
    fields = """records bases targets cds short_targets short_hits duplicate_cds C D n chimera
                rna_targets bi90 bi95""".split()
    samples = {}
    for run in RUNS:
        dest, folder = work/run, root/run
        bacterial = run in BACTERIA
        old, new = (read(d/"scores.json") for d in (dest, folder))
        require(new["freeze_sha256"] == sha(root/"freeze.json") and
                old["freeze_sha256"] == primary["freeze_sha256"], "score provenance")
        full = read(dest/"base/full.sets.json")["hits"]
        spans = None if bacterial else read(dest/"spans.json")
        rows, details, changes = {}, {}, {}
        for mode in (*BASES, *ARMS):
            fa = hybrid.paths(work, run)[mode] if mode in BASES else folder/"first"/(mode+".fa")
            metrics = (old if mode in BASES else new)["scores"][mode]
            data = report.previous.checked_sets(fa, metrics, bacterial)
            require(data["hits"] == {k: full[k] for k in prior.r.fasta(fa) if k in full},
                    "different witnesses than full")
            details[mode] = data
            row = {k: metrics[k] for k in fields if k in metrics}
            row.update(short_duplicate_cds=len(report.previous.duplicates(data).intersection(data["small"])),
                       swaps=0 if mode == "rep" else len(read(fa.with_suffix(".json"))["swaps"]))
            if not bacterial:
                row.update(report.previous.gene_counts(data["hits"], spans))
            row.update(costs(primary["samples"][run]["times"], lock["samples"][run]["times"], mode))
            rows[mode] = row
            if mode in ARMS:
                changes[mode] = {base: report.changes(details[base], data) for base in BASES}
        samples[run] = dict(species=names[run], panel="bacteria" if bacterial else "eukaryotes",
                            scores_sha256=sha(folder/"scores.json"), rows=rows, changes=changes)
    panels = {}
    for panel in ("bacteria", "eukaryotes"):
        members = [s["rows"] for s in samples.values() if s["panel"] == panel]
        panels[panel] = {m: {k: round(sum(r[m][k] for r in members), 6) for k in members[0][m]}
                         for m in (*BASES, *ARMS)}
    path = work/(STEM+".json")
    save(path, dict(snapshot=primary["snapshot"], exploratory=True, primary_sha256=sha(work/(hybrid.STEM+".json")),
                    freeze_sha256=sha(root/"freeze.json"), freeze=lock, panels=panels, samples=samples))
    print(len(samples), "libraries verified", sha(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "score", "report", *ARMS))
    parser.add_argument("work", type=Path)
    parser.add_argument("run", nargs="?", choices=RUNS)
    parser.add_argument("name", nargs="?", choices=TRIALS)
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(work.is_dir() and not work.is_relative_to(prior.plan.ROOT)
            and not work.stat().st_mode & 0o077, "private scratch outside project")
    root = work/"guard"
    if args.stage in ARMS:
        require(args.name and not (root/"freeze.json").exists(), "expected unfrozen trial")
        trial(work/args.run, root/args.run/args.name/(args.stage+".fa"))
        return
    require(not args.run and sha(hybrid.PREVIOUS) == hybrid.PIN, "expected pinned panel")
    study.panel.verified(work)
    methods = dict(primary=sha(work/"freeze.json"), guard=sha(Path(__file__)),
                   report=sha(Path(report.__file__)))
    if args.stage == "freeze":
        freeze(work, root, methods)
        return
    lock, primary = verify(work, root, methods)
    if args.stage == "score":
        score(work, root)
    else:
        summarize(work, root, lock, primary)


if __name__ == "__main__":
    main()
