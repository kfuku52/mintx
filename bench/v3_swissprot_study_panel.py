"""Pinned 0.7.1 build, matched assemblies and independent Phase 1 scoring."""
from pathlib import Path
import csv
import os
import platform
import shutil
import subprocess
import sys
import time

import v3_prokaryote_study as prior
from v3_prokaryote_study import OUTPUTS, panel, p, plan, r, require, sha

BASE = "d290bbf3b1feb8923383d146798ac47ef105e8a1"
SOURCE = "39a6396e49fd37255d7c458765ea32a69a19b3b93ada22dd4b92f7e15c124e48"
EXPORT = "9561a3403b914672c08e4075f6105609a132c00b730066c9e1242915fde8afb6"
VERSION = "0.7.1"
RUNS = prior.RUNS
SWISS = "b774748a050fd3de0bf2ad49b359ed59a2c2b02c89df3fe0679fafa446751794"
DM = "diamond version 2.2.6"
BENCH = Path(__file__).resolve().parent
read = r.read


def save(path, data):
    path.write_bytes(plan.encode(data))


def pins():
    prior.frozen()
    files = plan.source_files()
    require(plan.source_hash(files) == SOURCE and plan.digest(plan.encode(files)) == EXPORT,
            "wrong Cargo export")
    paths = [plan.REFERENCES, *plan.MODULES, "Cargo.lock", "docs/evidence/phase1_bacteria.json",
             "docs/evidence/phase1_lock.json", "docs/evidence/v3_redundancy.json"]
    paths.extend("bench/" + Path(m.__file__).name for m in
                 (prior, prior.paired, prior.worker, panel, p, plan, r))
    return {name: sha(plan.ROOT/name) for name in paths}


def timed(args):
    load = os.getloadavg()[0]
    start = time.monotonic()
    pid = os.posix_spawn(str(args[0]), list(map(str, args)), os.environ)
    _, status, usage = os.wait4(pid, 0)
    elapsed = time.monotonic()-start
    require(os.waitstatus_to_exitcode(status) == 0, "failed " + Path(args[0]).name)
    return dict(seconds=round(elapsed, 6), cpu_seconds=round(usage.ru_utime+usage.ru_stime, 6),
                rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
                load1=[round(load, 2), round(os.getloadavg()[0], 2)])


def version(binary, flag="--version"):
    return subprocess.check_output([binary, flag], text=True).strip()


def build(work, diamond, swiss):
    hashes = pins()
    require(sha(swiss) == SWISS and version(diamond, "version") == DM, "wrong Swiss-Prot or DIAMOND")
    require(sha(work/"mm.tar.gz") == panel.l.MM_SOURCE, "minimap2 source")
    subprocess.run(["cargo", "build", "--offline", "--locked", "--release", "--bin", "mintx",
                    "-j2", "--target-dir", work/"target"], cwd=plan.ROOT, check=True)
    shutil.copy2(work/"target/release/mintx", work/"base-mintx")
    shutil.copy2(diamond, work/"diamond")
    require(version(work/"base-mintx") == "mintx "+VERSION and
            version(work/"diamond", "version") == DM, "wrong binary")
    subprocess.run(["rustc", "--edition=2021", "-O", BENCH/"v3_swissprot_study.rs",
                    "-o", work/"orfs"], check=True)
    prior.lineage(work)
    db_time = timed([work/"diamond", "makedb", "--threads", "3", "--in", swiss,
                     "--db", work/"swiss.dmnd"])
    require(sha(swiss) == SWISS and hashes == pins(), "build input changed")
    meta = dict(base=BASE, source_sha256=SOURCE, export_sha256=EXPORT, pins=hashes,
                mintx=VERSION, diamond=DM, swiss_sha256=SWISS, lineage_sha256=panel.SHA,
                mm_sha256=panel.l.MM_SOURCE, minimap2=r.MM, db_build=db_time,
                db_bytes=(work/"swiss.dmnd").stat().st_size, tools=tools(work),
                rustc=version("rustc"), cargo=version("cargo"), python=platform.python_version(),
                system=platform.system(), macos=platform.mac_ver()[0], arch=platform.machine())
    save(work/"build.json", meta)


def tools(work):
    return dict(**prior.tools(work), **{name: sha(work/name)
                                      for name in ("orfs", "diamond", "swiss.dmnd")},
                orf_source=sha(BENCH/"v3_swissprot_study.rs"))


def verified(work):
    meta = read(work/"build.json")
    require(meta["pins"] == pins() and meta["tools"] == tools(work)
            and meta["swiss_sha256"] == SWISS and meta["base"] == BASE, "changed build or inputs")
    return meta


def assemble(work, run, repeat):
    """Same seven outputs and parameters as the overlap study, using this release."""
    meta = verified(work)
    mates = prior.inputs(work, run)
    dest = work/run
    out = dest/("repeat" if repeat else "base")
    out.mkdir()
    full, rep, mapping, conf, report, filtered, graph = (out/k for k in OUTPUTS)
    binary = work/"base-mintx"
    args = [binary, *prior.OPTIONS, "--scratch-dir", out, "-1", mates[0], "-2", mates[1], "-o", full,
            "--report", report, "--component-confidence", conf, "--representatives", rep,
            "--representative-map", mapping, "--filtered", filtered, "--gfa", graph]
    measurement = timed(args)
    stats = prior.stats(out)
    outputs = {k: sha(out/k) for k in OUTPUTS}
    n = r.subset(full, rep, mapping, outputs["full.fa"], int(stats["output_records"]))
    require(n == int(stats["representative_records"]) and
            sha(binary) == meta["tools"]["scorer_sha256"], "changed assembly")
    measurement.update(input_sha256=sha(dest/"input.json"), binary_sha256=sha(binary), outputs=outputs,
                       stats={k: v for k, v in stats.items() if not k.endswith("_ms")},
                       timing_ms=prior.paired.stages(out, dict(outputs=outputs)))
    if repeat:
        prior.repeat_check(prior.checked(work, run, "base"), measurement)
        for key in OUTPUTS:
            if key != "report.tsv":
                (out/key).unlink()
    save(out/"measurement.json", measurement)
    print(run, out.name, measurement["seconds"], stats["output_records"], n, flush=True)


def checked(work, run):
    prior.inputs(work, run)
    first = prior.checked(work, run, "base")
    repeat = read(work/run/"repeat/measurement.json")
    prior.repeat_check(first, repeat)
    require(prior.paired.stages(work/run/"repeat", repeat) == repeat["timing_ms"], "repeat report")
    return dict(first=first, warm=repeat)


def native(work, db, fa, n):
    path, ids = db
    summary, markers = fa.with_suffix(".summary"), fa.with_suffix(".markers")
    cmd = p.native_command(work, path, fa, 11, summary, markers)
    cmd[cmd.index("-t")+1] = str(prior.THREADS)
    subprocess.run([work/"base-mintx", *cmd[1:]], check=True)
    calls = {}
    previous = p.VERSION
    try:
        p.VERSION = VERSION
        with summary.open() as s, markers.open() as m:
            full, = csv.DictReader(s, delimiter="\t")
            result = p.recount(full, csv.DictReader(m, delimiter="\t"), ids, 11, n, calls=calls)
    finally:
        p.VERSION = previous
    return dict(C=result["C"], D=result["D"], n=result["n"], summary_sha256=sha(summary),
                marker_sha256=sha(markers)), calls


def score(work, run, db, fa):
    digest = sha(fa)
    metrics, sets = prior.quality(work/"minimap2-2.31/minimap2", fa, work/run, run)
    markers, calls = native(work, db, fa, metrics["records"])
    require(digest == sha(fa), "changed FASTA")
    details = fa.with_suffix(".sets.json")
    save(details, dict(**sets, calls=calls))
    print(run, fa.stem, metrics["cds"], metrics["short_hits"], markers["C"], markers["D"], flush=True)
    return dict(**metrics, **markers, fasta_sha256=digest, sets_sha256=sha(details))
