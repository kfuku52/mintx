"""Offline paired assembly replay. See docs/v3_supported_catalog.md."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
import time

if __package__:
    from . import v3_output_study as study
else:
    import v3_output_study as study

require, sha = study.require, study.sha
PREFIX = "v3_supported_catalog"
BASE = "d8db0f4eaecb20305f67f6b5e0167534c57027f8"
BASE_HASH = "39a6396e49fd37255d7c458765ea32a69a19b3b93ada22dd4b92f7e15c124e48"
COMMON = ("assemble --threads 2 --scratch-dir . -o full.fa --representatives rep.fa "
          "--representative-map map.tsv --component-confidence support.tsv --report report.tsv").split()
EXTRA = ["--supported-catalog", "supported.fa"]
OUTPUTS = ["full.fa", "rep.fa", "map.tsv", "support.tsv"]
DEV = {"SRR5285482", "SRR11214545"}
ARMS = ("base", "off", "on")


def order(library, trial):
    # One warmup for each binary/setting. Reverse adjacent measured triplets.
    offset = (library + max(trial - 1, 0) // 2) % 3
    arms = ARMS[offset:] + ARMS[:offset]
    return arms if trial % 2 else arms[::-1]


def measure(command, dest):
    """wait4 gives the peak of this child, not a high-water mark across trials."""
    load = os.getloadavg()[0]
    start = time.perf_counter()
    with subprocess.Popen(command, cwd=dest) as child:
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, command)
    wall = time.perf_counter() - start
    scale = 1 if sys.platform == "darwin" else 1024
    return dict(wall_s=round(wall, 4), cpu_s=round(usage.ru_utime + usage.ru_stime, 4),
                rss_mib=round(usage.ru_maxrss * scale / 2**20, 3), load1=round(load, 2))


def report(dest, pairs, enabled):
    with (dest / "report.tsv").open() as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    fields = dict(rows)
    require(len(rows) == len(fields) and fields["engine"] == "v3" and fields["threads"] == "2"
            and fields["organism"] == "eukaryote" and int(fields["input_records"]) == pairs * 2,
            "unexpected assembly settings")
    n, m = int(fields["output_records"]), int(fields["representative_records"])
    counts = {k: int(v) for k, v in fields.items() if k.startswith("supported_")}
    if enabled:
        size = counts["supported_records"]
        require(m <= size <= n and counts == dict(supported_records=size,
                supported_rescued=size - m, supported_pruned=n - size), "bad supported counts")
    else:
        require(not counts, "default report changed")
    common = [(k, v) for k, v in rows if k not in counts and not k.endswith("_ms")]
    return study.digest(study.plan.encode(common)), counts


def hashes(dest, names):
    return {name: sha(dest / name) for name in names}


def version(*cmd):
    return subprocess.check_output([*cmd, "--version"], text=True).strip()


def assemble(work, data, base, candidate, repeats):
    require(sys.platform in ("darwin", "linux"), "unknown ru_maxrss units")
    require(repeats >= 2 and repeats % 2 == 0, "use an even number of matched repetitions")
    require(version(base) == version(candidate) == "mintx 0.7.1" and sha(base) != sha(candidate),
            "need two distinct Mintx 0.7.1 binaries")
    work.mkdir(mode=0o700)
    meta = dict(snapshot=BASE, baseline_source=BASE_HASH,
                candidate_source=study.plan.source_hash(study.plan.source_files()),
                cargo_lock=sha("Cargo.lock"), rustc=version("rustc"), cargo=version("cargo"),
                python=platform.python_version(), system=platform.system(), release=platform.release(),
                machine=platform.machine(), logical_cpus=os.cpu_count(), baseline_binary=sha(base),
                candidate_binary=sha(candidate), common=COMMON, extra=EXTRA, repeats=repeats,
                manifest=sha(study.EVIDENCE / study.HOLD), libraries={})
    timings = []
    for i, (run, pairs, (left, right, _, _)) in enumerate(study.libraries(data)):
        root = work / run
        root.mkdir()
        shared = enabled = None
        for trial in range(repeats + 1):
            for position, arm in enumerate(order(i, trial), 1):
                dest = root / arm
                dest.mkdir(exist_ok=True)
                binary = base if arm == "base" else candidate
                extra = EXTRA if arm == "on" else []
                timing = measure([binary, *COMMON, *extra, "-1", left, "-2", right], dest)
                timings.append(dict(run=run, trial=trial, position=position, arm=arm, **timing))
                common, counts = report(dest, pairs, bool(extra))
                outputs = dict(hashes(dest, OUTPUTS), report_static=common)
                if shared is None:
                    shared = outputs
                require(shared == outputs, f"{run} {arm} {trial} changed baseline outputs")
                if extra:
                    supported = dict(counts, sha256=sha(dest / "supported.fa"))
                    if enabled is None:
                        enabled = supported
                    require(enabled == supported, f"{run} nondeterministic subset")
            print(run, trial, *(t["wall_s"] for t in timings[-3:]), flush=True)
        meta["libraries"][run] = dict(pairs=pairs, shared=shared, supported=enabled)
    require(sha(base) == meta["baseline_binary"] and sha(candidate) == meta["candidate_binary"],
            "binary changed during trials")
    study.save(work / "assembly.json", meta)
    study.save(work / "times.json", timings)


def check_assembly(root, entry):
    for arm in ARMS:
        dest = root / arm
        common, counts = report(dest, entry["pairs"], arm == "on")
        outputs = dict(hashes(dest, OUTPUTS), report_static=common)
        require(outputs == entry["shared"], f"{arm} assembly changed")
        if arm == "on":
            require(dict(counts, sha256=sha(dest / "supported.fa")) == entry["supported"],
                    "supported output changed")
    return root / "on"


def align(work, data, mapper):
    meta = study.read(work / "assembly.json")
    maps = dict(mapper=version(mapper), mapper_sha256=sha(mapper),
                options=study.OPTIONS, files={})
    require(maps["mapper"] == "2.31-r1302", "wrong mapper version")
    for run, _, (_, _, ref, _) in study.libraries(data):
        dest = check_assembly(work / run, meta["libraries"][run])
        full = study.queries(dest / "full.fa")
        study.write_query(dest / "stable.fa", study.canonical(full))
        for method, filename in (("original", "full.fa"), ("stable", "stable.fa")):
            with (dest / f"{method}.paf").open("wb") as out:
                subprocess.run([mapper, *study.OPTIONS, ref, dest / filename],
                               check=True, cwd=dest, stdout=out)
        maps["files"][run] = hashes(dest, ["stable.fa", "original.paf", "stable.paf"])
        print(run, "mapped", flush=True)
    study.save(work / "maps.json", maps)


def catalogs(dest):
    """Verify byte-identical FASTA records, including header, wrapping and order."""
    full = study.queries(dest / "full.fa")
    records = {}
    for record in (dest / "full.fa").read_bytes().split(b">")[1:]:
        records[record.split(None, 1)[0].decode()] = b">" + record
    require(list(records) == list(full), "bad full FASTA")
    ids = {"full": set(full)}
    for name in ["rep", "supported"]:
        path = dest / f"{name}.fa"
        keep = set(study.queries(path))
        require(keep <= ids["full"] and path.read_bytes() ==
                b"".join(record for q, record in records.items() if q in keep),
                f"{name} must be an exact ordered subset")
        ids[name] = keep
    require(ids["rep"] <= ids["supported"], "lost a representative")
    for q, row in zip(full, study.rows(dest / "map.tsv"), strict=True):
        r = row["representative"]
        require(q == row["transcript"] and int(row["length"]) == len(full[q])
                and r in ids["rep"] and (r == q) == (q in ids["rep"]), "invalid map")
    fields = dict(csv.reader((dest / "report.tsv").read_text().splitlines(), delimiter="\t"))
    for name, key in zip(ids, ["output_records", "representative_records", "supported_records"]):
        require(len(ids[name]) == int(fields[key]), "report count mismatch")
    return full, ids


def evaluate(dest, ref_path, quant, run):
    if __package__:
        from . import v3_supported_catalog_metrics as metrics
    else:
        import v3_supported_catalog_metrics as metrics
    full, ids = catalogs(dest)
    ref, genes, _, _ = study.reference(ref_path, quant)
    eligible, low = metrics.recovery.read_targets(None, quant)
    shallow = metrics.recovery.read_low_depth(dest / "support.tsv", {q: len(s) for q, s in full.items()})
    results, original, changes = [], {}, {}
    for method in ["original", "stable"]:
        names = metrics.labels(full, method == "stable")
        if method == "stable":
            query = study.queries(dest / "stable.fa")
            require(list(query) == list(names) and all(query[n] == full[q] for n, q in names.items()),
                    "changed stable labels")
        graphs, spans = metrics.evidence(dest / f"{method}.paf", full, names, eligible, ref)
        changes[method] = {}
        for name, keep in ids.items():
            current = metrics.score(keep, graphs, spans, full, ref, genes, eligible, low, shallow)
            if name == "full":
                parent = current
            if method == "original":
                original[name] = current
            turnover, edges = metrics.compare(current, parent)
            ties, tie_edges = metrics.compare(current, original[name])
            changes[method][name] = dict(vs_full=turnover, vs_original=ties)
            losses = {f"lost_{k}": len(turnover.get(k, {}).get("lost", []))
                      for k in ("hits90", "hits95", "matches", "matches95", "low", "short",
                                "gene_matches", "genes", "multi", "union90")}
            split = "dev" if run in DEV else ("revision" if run == study.FLY else "held")
            results.append(dict(run=run, split=split, method=method,
                                catalog=name, **current[0], **losses, **edges,
                                **{"tie_" + k: v for k, v in tie_edges.items()}))
    return results, changes


def write_table(path, rows):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cost(times):
    """Per-run medians, then sums over runs (maximum for peak RSS)."""
    totals = {}
    for arm in ARMS:
        totals[arm] = {}
        for key in ("wall_s", "cpu_s", "rss_mib"):
            values = [median(t[key] for t in times if t["trial"] and t["arm"] == arm
                             and t["run"] == run) for run in sorted({t["run"] for t in times})]
            totals[arm][key] = round(max(values) if key == "rss_mib" else sum(values), 5)
    return totals


def removals(dest):
    """Describe sequence containment separately from the graph decision."""
    full = study.queries(dest / "full.fa")
    removed = full.keys() - study.queries(dest / "supported.fa").keys()
    reps = {r["transcript"]: r["representative"] for r in study.rows(dest / "map.tsv")}
    affix = 0
    for q in removed:
        s, rep = full[q], full[reps[q]]
        ends = (s, s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1])
        affix += rep.startswith(ends) or rep.endswith(ends)
    return dict(exact_end=affix, other=len(removed) - affix,
                bases=sum(len(full[q]) for q in removed))


def results(work, data, out):
    meta = study.read(work / "assembly.json")
    require(meta["candidate_source"] == study.plan.source_hash(study.plan.source_files()),
            "different candidate sources")
    maps = study.read(work / "maps.json")
    times = study.read(work / "times.json")
    rows, changes = [], {}
    expected = []
    for i, (run, pairs, (_, _, ref, quant)) in enumerate(study.libraries(data)):
        entry = meta["libraries"][run]
        require(entry["pairs"] == pairs, "pair count mismatch")
        dest = check_assembly(work / run, entry)
        files = maps["files"][run]
        require(hashes(dest, files) == files, "changed alignment files")
        for trial in range(meta["repeats"] + 1):
            expected.extend((run, trial, p, a) for p, a in enumerate(order(i, trial), 1))
        scores, detail = evaluate(dest, ref, quant, run)
        entry["pruned"] = removals(dest)
        changes[run] = detail
        rows.extend(scores)
        print(run, "supported vs full", *(list(detail[m]["supported"]["vs_full"]) for m in detail))
    require(expected == [(t["run"], t["trial"], t["position"], t["arm"]) for t in times],
            "missing or misordered trial")
    out.mkdir(mode=0o700)
    scores = out / f"{PREFIX}.tsv"
    timing = out / f"{PREFIX}_timing.tsv"
    write_table(scores, rows)
    write_table(timing, times)
    study.save(out / "turnover.json", changes)
    meta.update(mappings=maps, scores=sha(scores), timing=sha(timing), costs=cost(times),
                turnover=sha(out / "turnover.json"),
                scripts=hashes(Path(__file__).parent, [f"{PREFIX}{suffix}.py"
                                                       for suffix in ("", "_metrics")]))
    study.save(out / f"{PREFIX}.json", meta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="stage", required=True)
    for stage, names in [("assemble", ("base", "candidate")), ("align", ("mapper",)),
                         ("results", ("out",))]:
        cmd = commands.add_parser(stage)
        for key in ("work", "data", *names):
            cmd.add_argument(key, type=lambda s: Path(s).absolute())
        if stage == "assemble":
            cmd.add_argument("--repeats", type=int, default=6)
    args = parser.parse_args()
    if args.stage == "assemble":
        assemble(args.work, args.data, args.base, args.candidate, args.repeats)
    elif args.stage == "align":
        align(args.work, args.data, args.mapper.resolve())
    else:
        results(args.work, args.data, args.out)


if __name__ == "__main__":
    main()
