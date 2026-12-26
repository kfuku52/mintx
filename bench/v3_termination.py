"""Matched Phase 1 termination replay. See docs/v3_termination.md."""
import argparse
from collections import defaultdict
import csv
from datetime import datetime
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile

import v3_fragment_recovery as f
from v3_fragment_recovery import p, panel, plan, r, require, sha, v

HEAD = "6b43c5c72801c8a51a2bb805db26975c81e08632"
BASE = "0d8bf556c8a5165f738918c3d0827fe5dd336b84c657f8e9d6a874c826224d12"
DEV = "SRR9945457"
RUNS = (DEV, *list(p.PANEL)[3:], *list(p.PANEL)[:2])
BUILDS = ("current", "candidate")
STEM = "v3_termination"
FILES = [
    "bench/v3_termination.py", "bench/test_v3_termination.py",
    "crates/mintx-v3/src/paths.rs", "crates/mintx-v3/src/termination.rs",
    "crates/mintx-v3/src/tests.rs", "docs/v3.md", "docs/v3_termination.md",
    "docs/evidence/v3_termination.json", "docs/evidence/v3_termination.tsv",
    "docs/evidence/v3_termination_audit.tsv", "tests/cli_v3.rs",
]


def build(work, root, label):
    target = work/("target-"+label)
    target.mkdir()
    subprocess.run(["cargo", "build", "--release", "--locked", "--offline", "-j", "4",
                    "--target-dir", target], cwd=root, check=True)
    shutil.copy2(target/"release/mintx", work/label)


def base(work):
    files = plan.source_files()
    require(plan.source_hash(files) == BASE, "start from the supplied 0.7.0 tree")
    build(work, plan.ROOT, "current")
    root = work/"src-prior"
    for name, digest in files.items():
        dest = root/name
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(plan.ROOT/name, dest)
        require(sha(dest) == digest, name)
    path = root/f.PATHS
    source = path.read_text()
    site = "self.seed_walk(id, recover)"
    require(source.count(site) == 1, "unexpected seed walk")
    path.write_text(source.replace(site, "self.seed_walk(id, false)").replace(
        "let recover = eukaryote", "let _recover = eukaryote"))
    build(work, root, "prior")
    path.write_text(f.probe_source(source))
    build(work, root, "probe")
    path.write_text(source)


def freeze(work):
    source = plan.source_hash(plan.source_files())
    build(work, plan.ROOT, "candidate")
    binaries = {label: sha(work/label) for label in ("prior", *BUILDS)}
    require(len(set(binaries.values())) == 3 and source != BASE and
            source == plan.source_hash(plan.source_files()), "stale or changed build")
    data = dict(source=source, binaries=binaries, development=[DEV],
                frozen=datetime.now().astimezone().isoformat())
    (work/"freeze.json").write_bytes(plan.encode(data))


def verify(work):
    data = r.read(work/"freeze.json")
    require(data["source"] == plan.source_hash(plan.source_files()) and
            data["binaries"] == {label: sha(work/label) for label in ("prior", *BUILDS)},
            "source or binary changed after freeze")
    return data


def archived():
    path = p.EVIDENCE/"v3_fragment_recovery.tsv"
    info = r.read(path.with_suffix(".json"))
    require(sha(path) == info["tables"][path.name]["sha256"], "changed fragment evidence")
    return info, {(x["run"], x["build"], x["catalog"]): x for x in f.read_table(path)}


def tools(work):
    mm = work/"minimap2-2.31/minimap2"
    require(sha(work/"mm.tar.gz") == panel.l.MM_SOURCE and
            subprocess.check_output([mm, "--version"]).strip() == r.MM.encode(), "minimap2")
    return dict(minimap2_sha256=sha(mm), scorer_sha256=sha(work/"current"))


class SaveGenome(f.SaveRNA):
    def redirect(self, args, dest):
        super().redirect(args, dest)
        if dest.name == "genomic.paf":
            shutil.copyfile(dest, self.paf.with_suffix(".genome.paf"))


def score(work, run, build):
    """Use only the eukaryote profile. Preserve both exact RNA PAFs."""
    worker = v.frozen(work)
    dest = work/run
    out = dest/build
    data = f.check_measurement(work, run, build)
    binaries = tools(work)
    db = p.EUK_DB
    path = work/f"{db.name}.{db.date}.tar.gz"
    require(sha(path) == db.sha256, "lineage archive")
    with tarfile.open(path) as tf:
        ids = [Path(m.name).stem for m in tf if m.name.endswith(".hmm")]
    require(len(ids) == len(set(ids)) == db.n, "lineage inventory")
    binary = work/"current"
    subprocess.run([binary, "db", "ensure", "completeness", "--lineage", path,
                    "--db-dir", work/"db", "--no-auto-download-db"], check=True)
    code = 6 if run == p.CILIATE else 1
    rows = []
    for kind in ("full", "rep"):
        fa = out/(kind+".fa")
        save = SaveGenome if (run, build, kind) == (DEV, "current", "full") else f.SaveRNA
        q = v.quality(save(worker, out/(kind+".paf")), work/"minimap2-2.31/minimap2", run, dest, fa)
        summary, markers = fa.with_suffix(".summary"), fa.with_suffix(".markers")
        cmd = p.native_command(work, path, fa, code, summary, markers)
        subprocess.run([binary, *cmd[1:]], check=True)
        previous = p.VERSION
        try:
            p.VERSION = "0.7.0"
            with summary.open() as s, markers.open() as m:
                full, = csv.DictReader(s, delimiter="\t")
                native = p.recount(full, csv.DictReader(m, delimiter="\t"), set(ids), code, q["records"])
        finally:
            p.VERSION = previous
        bases = sum(len(s) for _, _, s in worker.ev.read_fasta(fa))
        rows.append(dict(run=run, build=build, catalog=kind, bases=bases, **q,
                         **{k: native[k] for k in ("C", "D", "n")},
                         summary_sha256=sha(summary), marker_sha256=sha(markers),
                         fasta_sha256=data["outputs"][fa.name]))
    (out/"scores.json").write_bytes(plan.encode(dict(tools=binaries, rows=rows)))


def hit_sets(worker, path, refs):
    """Key by the complete eligible RNA sequence within one library."""
    complete, overhang = defaultdict(list), defaultdict(list)
    for h in worker.ev.parse_paf(path):
        if (h["target"] not in refs or h["identity"] < .95 or h["block"] < 100
                or 10*(h["tend"]-h["tstart"]) < 9*h["tlen"]):
            continue
        bilateral = 10*(h["qend"]-h["qstart"]) >= 9*h["qlen"]
        (complete if bilateral else overhang)[refs[h["target"]]].append(h)
    return complete, overhang


def turnover(prior, current, candidate):
    gains, losses = current-prior, prior-current
    return dict(gained=len(gains), lost=len(losses), retained=len(gains & candidate),
                regained=len(losses & candidate), new_hits=len(candidate-current),
                new_losses=len(current-candidate))


def audit(worker, dest, run, kind):
    ids = set(r.read(dest/"eligible.json"))
    refs = {k: s for k, _, s in worker.ev.read_fasta(dest/"rna.fna.gz") if k in ids}
    require(ids == refs.keys(), "missing eligible sequences")
    (a, ax), (b, bx), (c, _) = [hit_sets(worker, dest/name/(kind+".paf"), refs)
                                for name in ("prior", *BUILDS)]
    A, B, C = a.keys(), b.keys(), c.keys()
    counts = turnover(A, B, C)
    preexisting = (ax.keys() & bx.keys()) - (A | B)
    counts.update(preexisting=len(preexisting), repaired=len(preexisting & C))
    if kind != "full":
        return counts, []
    complete = {h["query"] for hs in b.values() for h in hs}
    # On a new loss also retain the best surviving alignment, even if
    # shortening has made it a partial. This never changes the hit sets.
    missed = B-C
    fallback = defaultdict(list)
    if missed:
        for h in worker.ev.parse_paf(dest/"candidate/full.paf"):
            s = refs.get(h["target"])
            if s in missed and h["identity"] >= .95 and h["block"] >= 100:
                fallback[s].append(h)
    queries = [{k: s for k, _, s in worker.ev.read_fasta(dest/name/"full.fa")}
               for name in ("prior", *BUILDS)]
    rows = []
    groups = [("loss", A-B), ("gain", B-A), ("other_loss", (B-C) & A),
              ("earlier_overhang", preexisting & C), ("other_gain", C-(A | B | preexisting))]
    for label, targets in groups:
        for s in sorted(targets):
            row = dict(run=run, change=label, rna_sha256=plan.digest(s.encode()), length=len(s),
                       prior=int(s in A), current=int(s in B), candidate=int(s in C))
            # Representative alignments for diagnosis only, never for hit membership.
            hits = [max(hs, key=lambda h: (h["matches"], (h["qend"]-h["qstart"])/h["qlen"]))
                    if hs else None for hs in (a.get(s) or ax.get(s), b.get(s) or bx.get(s), c.get(s) or fallback.get(s))]
            for key, hit in zip(("prior", *BUILDS), hits):
                if hit:
                    row[key+"_query"] = hit["query"]
                    row[key+"_length"] = hit["qlen"]
                    row[key+"_target_span"] = hit["tend"] - hit["tstart"]
            old, now, new = hits
            if now:
                q = now["query"]
                row.update(left=now["qstart"], right=now["qlen"]-now["qend"],
                           strand=now["strand"], also_bilateral=int(q in complete))
                for index, key, h in [(0, "prior", old), (2, "candidate", new)]:
                    if h:
                        seq = queries[index][h["query"]]
                        longer = queries[1][q]
                        row[key+"_offset"] = max(longer.find(seq), longer.find(seq.translate(f.COMPLEMENT)[::-1]))
            row["target"] = (old or now or new)["target"]
            rows.append(row)
    return counts, rows


def prepare(work, run):
    verify(work)
    dest = work/run
    require(not dest.exists(), "use a fresh run directory")
    require(shutil.disk_usage(work).free > 30*2**30 and
            sum(x.stat().st_size for x in work.rglob("*") if x.is_file()) < 35*2**30,
            "scratch headroom")
    f.fetch(work, run)
    f.sample(work, run)
    retire_raw(dest, run)


def retire_raw(dest, run):
    for i in (1, 2):
        (dest/f"{run}_{i}.fastq.gz").unlink()
        (dest/"reads"/f"{plan.SMALL}_{i}.fq").unlink()


def prior_align(work, run):
    worker = v.frozen(work)
    dest = work/run
    tools(work)
    for kind in ("full", "rep"):
        out = dest/"prior"
        worker.redirect([work/"minimap2-2.31/minimap2", *worker.ev.REFERENCE_ALIGNMENT_OPTIONS,
                         "-t", "4", dest/"rna.fna.gz", out/(kind+".fa")], out/(kind+".paf"))


def check_history(work, run):
    info, scores = archived()
    dest = work/run
    state = panel.cutoff(r.read(work/"state.json"))
    f.match_input(run, r.read(dest/"input.json"), info["inputs"][run], state["receipts"])
    for build, old in (("prior", "baseline"), ("current", "final")):
        first = f.check_measurement(work, run, build)
        expected = info["runs"][run][old]["first"]
        require(first["input_sha256"] == expected["input_sha256"]
                and first["report_without_time"] == expected["report_without_time"]
                and all(first["outputs"][x] == expected["outputs"][x]
                        for x in v.OUTPUTS if x != "report.tsv"), run+" archived "+build)
        for kind in ("full", "rep"):
            require(sha(dest/build/(kind+".paf")) == scores[run, old, kind]["rna_paf_sha256"],
                    run+" archived "+build+" "+kind+" PAF")


def measure(work, run):
    verify(work)
    for label in ("prior", *BUILDS):
        v.assemble(work, run, label)
    prior_align(work, run)
    for label in (reversed(BUILDS) if list(p.PANEL).index(run) % 2 == 0 else BUILDS):
        v.assemble(work, run, label, "-repeat")
    for label in BUILDS:
        score(work, run, label)
    if run == DEV:
        (work/run/"baseline").symlink_to("current")
        f.probe(work, run)
    if noisy(work/run):
        recheck(work, run)
    finish(work, run)


def noisy(dest):
    times = [r.read(dest/(label+"-repeat")/"measurement.json")["seconds"] for label in BUILDS]
    return max(times) > 1.2*min(times)


def recheck(work, run):
    # Reverse the warm order, retaining the first measurement as well.
    for label in (BUILDS if list(p.PANEL).index(run) % 2 == 0 else reversed(BUILDS)):
        v.assemble(work, run, label, "-recheck")


def finish(work, run):
    verify(work)
    check_history(work, run)
    worker = v.frozen(work)
    for label in BUILDS:
        f.checked_rows(work, worker, run, label, tools(work))
    v.validate(work/run, run)
    for i in (1, 2):
        (work/run/"reads"/f"{plan.TARGET}_{i}.fq").unlink()


def diagnose(worker, dest, audit_rows):
    """Check the closest boundary between long flanks to each lost RNA end."""
    out = dest/"diagnosis"
    genome = dest/"current/full.genome.paf"
    require(sha(genome) == r.read(dest/"current/scores.json")["rows"][0]["genome_paf_sha256"],
            "development genome PAF")
    for name in v.OUTPUTS[:-1]:
        require(sha(out/name) == sha(dest/"current"/name), "development probe changed output")
    with (out/"report.tsv").open() as stream:
        k = int(dict(csv.reader(stream, delimiter="\t"))["k"])
    lost = [x for x in audit_rows if x["change"] == "loss"]
    queries = {x["current_query"] for x in lost}
    aligned = defaultdict(int)
    for h in worker.ev.parse_paf(genome):
        if h["query"] in queries and h["identity"] >= .95 and h["block"] >= 100:
            aligned[h["query"]] = max(aligned[h["query"]], h["qend"]-h["qstart"])
    paths, overlaps, lengths = {}, {}, {}
    with (out/"graph.gfa").open() as graph:
        for line in graph:
            if line[0] not in "SP":
                continue
            record, name, value, *tail = line.rstrip().split("\t")
            if record == "S":
                lengths[int(name[1:])] = len(value)
            elif record == "P" and name in queries:
                paths[name] = [f.oriented(h[:-1], h[-1]) for h in value.split(",")]
                overlaps[name] = [int(x[:-1]) for x in tail[0].split(",") if x != "*"]
    selected = defaultdict(list)
    for row in lost:
        q = row["current_query"]
        row["genome_span"] = aligned[q]
        path, skip = paths[q], overlaps[q]
        if row["right"] < row["left"]:
            path, skip = f.reverse(path), skip[::-1]
        offset, left = 0, None
        choices = []
        for h, overlap in zip(path, [0, *skip], strict=True):
            size = lengths[abs(h)]
            offset += size-overlap
            if size > 2*k:
                if left is not None:
                    choices.append((abs(end-row["current_length"]+max(row["left"], row["right"])), left, h))
                left, end = h, offset
        require(offset == row["current_length"], "nonstandard path overlap")
        if choices:
            row["boundary_distance"], x, y = min(choices, key=lambda item: item[0])
            row["votes"] = 0
            selected[x, y].append(row)
    with (out/"links.tsv").open() as links:
        for line in links:
            x, y, n = map(int, line.split())
            for pair in ((x, y), (-y, -x)):
                for row in selected.get(pair, ()):
                    row["votes"] = n


def report(work):
    freeze_info = verify(work)
    worker = v.frozen(work)
    scoring = tools(work)
    _, historical = archived()
    rows, changes, inputs = [], [], {}
    for run in p.PANEL:
        check_history(work, run)
        dest = work/run
        source = r.read(dest/"input.json")
        ids = set(r.read(dest/"eligible.json"))
        require(sha(dest/"eligible.json") == source["expression"]["eligible_sha256"]
                and all(sha(dest/k) == h for k, h in source["refs"].items()), "reference changed")
        inputs[run] = dict(mates=source["qc"]["samples"][str(plan.TARGET)]["sha256"],
                           input_sha256=sha(dest/"input.json"), eligible=sha(dest/"eligible.json"),
                           references=source["refs"])
        for label in BUILDS:
            both, timings = f.checked_rows(work, worker, run, label, scoring)
            for row in both:
                kind = row["catalog"]
                old = historical[run, "final", kind]
                if label == "current":
                    for key in ("matches", "matches95", "short_hits", "partial", "chimera", "C", "D",
                                "fasta_sha256", "marker_sha256", "summary_sha256", "genome_paf_sha256"):
                        require(str(row[key]) == old[key], f"{run} {kind} changed current {key}")
                    prior = dest/"prior"/(kind+".paf")
                    row.update(prior_paf_sha256=sha(prior), prior_fasta_sha256=sha(prior.with_suffix(".fa")),
                               prior_matches=worker.oto.summarize(prior, ids)["bi90"]["one_to_one"])
                    require(row["prior_matches"] == int(historical[run, "baseline", kind]["matches"]),
                            "diagnostic matches")
                else:
                    counts, details = audit(worker, dest, run, kind)
                    require((counts["gained"], counts["lost"]) ==
                            (int(old["gained_sequences"]), int(old["lost_sequences"])), "turnover")
                    if run == DEV and kind == "full":
                        diagnose(worker, dest, details)
                    row.update(counts)
                    changes.extend(details)
                if kind == "full":
                    row.update(storage=timings["repeat"]["storage"],
                               warm_build_ms=timings["repeat"]["timing_ms"]["build_ms"],
                               warm_inference_ms=timings["repeat"]["timing_ms"]["inference_ms"])
                    if noisy(dest):
                        other = f.check_measurement(work, run, label, "-recheck")
                        v.compare(other, timings["first"])
                        require(other["report_without_time"] == timings["first"]["report_without_time"],
                                "recheck report changed")
                        row.update(recheck_seconds=other["seconds"], recheck_rss_bytes=other["rss_bytes"],
                                   recheck_build_ms=other["timing_ms"]["build_ms"],
                                   recheck_inference_ms=other["timing_ms"]["inference_ms"])
                rows.append(row)
    # End on a populated field even for turnover groups with no overhang.
    fields = list(dict.fromkeys(k for row in changes for k in row if k != "target")) + ["target"]
    changes = [{k: row.get(k, "") for k in fields} for row in changes]
    tables = {}
    for suffix, data in (("", rows), ("_audit", changes)):
        path = work/(STEM+suffix+".tsv")
        f.write_table(path, data)
        tables[path.name] = dict(rows=len(data), sha256=sha(path))
    meta = dict(files=FILES, supplied_head=HEAD, base=BASE, freeze=freeze_info, version="0.7.0",
                pairs=plan.TARGET, threads=4, seed=plan.SEED, options=r.OPTIONS, quant=False,
                system=[platform.system(), platform.mac_ver()[0] or platform.release(), platform.machine()],
                rustc=subprocess.check_output(["rustc", "-V"], text=True).strip(),
                python=platform.python_version(), probe_sha256=sha(work/"probe"),
                order=RUNS, candidate_first_warm=list(p.PANEL)[::2],
                recheck=[run for run in RUNS if noisy(work/run)],
                snapshot=panel.SNAPSHOT, package=f.campaign.PACKAGE, minimap2=r.MM,
                minimap2_source=panel.l.MM_SOURCE, lineage=p.EUK_DB.sha256, tools=scoring,
                inputs=inputs, tables=tables, fragment_evidence=sha(p.EVIDENCE/"v3_fragment_recovery.tsv"),
                scripts={x: sha(plan.ROOT/"bench"/x) for x in
                         ("v3_termination.py", "v3_fragment_recovery.py", "v3_redundancy.py", "phase1_worker.py")})
    (work/(STEM+".json")).write_bytes(plan.encode(meta))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("base", "init", "freeze", "run", "report"))
    parser.add_argument("work", type=Path)
    parser.add_argument("runs", nargs="*")
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(work.is_dir() and not work.is_relative_to(plan.ROOT) and not work.stat().st_mode & 0o077,
            "use private scratch outside the project")
    require(all(x in p.PANEL for x in args.runs) and len(set(args.runs)) == len(args.runs)
            and (args.action == "run") == bool(args.runs), "specify distinct eukaryotes for run only")
    if args.action == "base":
        base(work)
    elif args.action == "init":
        state = panel.cutoff(p.snapshot(limit=panel.LIMIT))
        (work/"state.json").write_bytes(plan.encode(state))
        r.package(work)
        v.frozen(work)
    elif args.action == "freeze":
        freeze(work)
    elif args.action == "run":
        for run in args.runs:
            prepare(work, run)
            measure(work, run)
    else:
        report(work)


if __name__ == "__main__":
    main()
