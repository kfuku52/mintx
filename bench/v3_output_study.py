"""Offline full-output accounting and query-label sensitivity study. See docs/v3_output_study.md."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import time

# Keep the original study helpers available to callers of this driver.
if __package__:
    from . import evaluate_real_rnaseq_assemblies as ev, phase1_plan as plan
    from .v3_output_study_classify import (
        BINS, COMP, Classification, canonical, classify, differences, partition, queries,
        reference, rows, signals, split_evidence,
    )
else:
    import evaluate_real_rnaseq_assemblies as ev
    import phase1_plan as plan
    from v3_output_study_classify import (
        BINS, COMP, Classification, canonical, classify, differences, partition, queries,
        reference, rows, signals, split_evidence,
    )

digest, require, sha = plan.digest, plan.require, plan.sha
EVIDENCE = plan.ROOT / "docs/evidence"
FLY = "SRR27930027"
THREADS = "2"
OPTIONS = [*ev.REFERENCE_ALIGNMENT_OPTIONS, "-t", THREADS]
ASSEMBLE = "assemble --threads 2 --scratch-dir . -o full.fa --representatives rep.fa".split() + [
    "--representative-map", "map.tsv", "--report", "report.tsv", "--filtered", "filtered.fa"]
HOLD = "recovery_inputs.tsv"
SCRIPTS = ("v3_output_study.py", "v3_output_study_classify.py", "transcript_output.py",
           "one_to_one_recovery.py", "evaluate_real_rnaseq_assemblies.py", "phase1_plan.py",
           "phase1_representatives.py")
MEASURED_COMMIT = "8caa3acb645383693e9000ba5ee1f82608b8a643"
PUBLIC_COMMIT = "02bded409c88d8f3ef0ac430b7b2621d8487b31f"
SOURCE = "bee01994ae69c4c38812755e21c210615943ef9616911968d3d6713a71ca5fb3"
# The historical source_hash excludes tests/. Also check the entire public export.
BASE_FILES_SHA = "61755018ff1363ca9d91e2945364649a8ed93ab19accf8661b4b256013bbc836"
MEASURED_LOCK = "5da7e964e0896f5f323c39652d00178d0b4829373bddda19403111fb44654f9f"
PUBLIC_LOCK = "dd5fb7fe02c9908d6addf1b25e0c1fd50e6f4ff3e72dcdd7aba01710b7773151"
PUBLIC_FRAGMENT = "9aaa62876195ef92118cc0a288d788c3db940d35fb5c30aee59e4b9cc32ee144"


def save(path, data):
    path.write_bytes(plan.encode(data))


def read(path):
    return json.loads(path.read_bytes())


def source_files(root):
    """Hash a standalone Cargo export, including files outside the historical digest."""
    require(not root.is_symlink() and {p.name for p in root.iterdir()} ==
            {"Cargo.toml", "Cargo.lock", "crates", "src", "tests"}, "unexpected source root")
    files = {}
    for path in sorted(root.rglob("*")):
        require(not path.is_symlink() and (path.is_dir() or path.is_file()), "unsafe source entry")
        if path.is_file():
            files[path.relative_to(root).as_posix()] = sha(path)
    return files


def checked_base(root):
    files = source_files(root)
    require(plan.source_hash(files) == SOURCE, "wrong 0.7.0 baseline")
    require(digest(plan.encode(files)) == BASE_FILES_SHA, "changed public export")
    return files


def build(work):
    root = work / "base"
    files = checked_base(root)
    target = work / "target"
    target.mkdir()
    subprocess.run(["cargo", "build", "--release", "--locked", "--offline", "-j2",
                    "--target-dir", target], cwd=root, check=True)
    require(source_files(root) == files, "source changed during build")
    save(work / "build.json", dict(commit=PUBLIC_COMMIT, source=plan.source_hash(files),
                                   binary=sha(target / "release/mintx")))


def libraries(data):
    require(sha(EVIDENCE / HOLD) == "15d67789c37c9bbca0e788ff31665cae95b884b940d9d5593856b69e4c6f8a51",
            "changed recovery inputs")
    for row in rows(EVIDENCE / HOLD):
        run = row["run"]
        if run == FLY:
            base = data / "dec19-isoforms"
            files = [base / "fly150" / f"reads_{i}.fq.gz" for i in (1, 2)]
            files += [base / "flyref/Drosophila_melanogaster.BDGP6.54.cdna.all.fa",
                      base / "fly150/salmon/quant.sf"]
        else:
            base = data / "graph-ablation-20261225/inputs" / run
            files = [base / name for name in ("r1.fq", "r2.fq", "templates.fa")]
            files.append(data / "shirokane-v3-busco-20261220/input" / run / "quant.sf")
        for name, path in zip(("r1", "r2", "reference", "salmon"), files, strict=True):
            require(sha(path) == row[name], f"{run} {name} hash")
        eligible = sorted(ev.read_expressed_transcripts(files[3]))
        require(len(eligible) == int(row["eligible"]) and
                digest(json.dumps(eligible).encode()) == row["eligible_sha256"], f"{run} eligible IDs")
        yield run, int(row["pairs"]), files


def timed(command, dest, stdout=None):
    start_load = os.getloadavg()[0]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    subprocess.run(command, cwd=dest, stdout=stdout, check=True)
    wall = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
    return dict(wall_s=round(wall, 4), cpu_s=round(cpu, 4), load1=round(start_load, 2))


def assemble(work, data, binary):
    import phase1_representatives as reps

    meta = read(work / "build.json")
    require(meta == dict(commit=PUBLIC_COMMIT, source=plan.source_hash(checked_base(work / "base")),
                         binary=sha(binary)), "changed build")
    version = subprocess.check_output([binary, "--version"], text=True).strip()
    require(version == "mintx 0.7.0", "wrong version")
    meta.update(mintx=version, args=ASSEMBLE, libraries={})
    for run, pairs, (left, right, _, _) in libraries(data):
        dest = work / run
        dest.mkdir()
        timing = timed([binary, *ASSEMBLE, "-1", left, "-2", right], dest)
        report = dict(csv.reader((dest / "report.tsv").read_text().splitlines(), delimiter="\t"))
        require((report["engine"], report["organism"], report["threads"], int(report["input_records"]))
                == ("v3", "eukaryote", THREADS, pairs * 2), "assembly settings")
        full = sha(dest / "full.fa")
        n = int(report["output_records"])
        m = reps.subset(dest / "full.fa", dest / "rep.fa", dest / "map.tsv", full, n)
        meta["libraries"][run] = dict(**timing, pairs=pairs, records=n, representatives=m,
                                     full=full, rep=sha(dest / "rep.fa"), map=sha(dest / "map.tsv"))
        print(run, n, m, timing, flush=True)
    save(work / "assembly.json", meta)


def variant(records, change):
    names = list(records)
    if change == "order":
        return dict(reversed(records.items()))
    if change == "swap":
        names.reverse()
    elif change == "pair":
        i, j = names.index("tx1962"), names.index("tx1963")
        names[i], names[j] = names[j], names[i]
    else:
        require(change == "original", "unknown permutation")
    return dict(zip(names, records.values(), strict=True))


def treatments(run):
    return ["original", "swap", "order"] + (["pair"] if run == FLY else [])


def write_query(path, names):
    with path.open("w") as out:
        for name, seq in names.items():
            out.write(f">{name}\n{seq}\n")


def align(work, data, mm):
    assembly = read(work / "assembly.json")
    require(assembly["source"] == plan.source_hash(plan.source_files()), "different build source")
    meta = dict(minimap2=subprocess.check_output([mm, "--version"], text=True).strip(),
                binary=sha(mm), options=OPTIONS, indexes={}, genome={}, mappings=[])
    for n, (run, _, (_, _, ref, _)) in enumerate(libraries(data)):
        dest = work / run
        key = sha(ref)
        index = work / (key + ".mmi")
        if key not in meta["indexes"]:
            timing = timed([mm, "-x", "asm5", "-t", THREADS, "-d", index, ref], dest)
            meta["indexes"][key] = dict(**timing, sha256=sha(index))
        for j, catalog in enumerate(("full", "rep")):
            fasta = dest / (catalog + ".fa")
            require(sha(fasta) == assembly["libraries"][run][catalog], "changed catalog")
            records = queries(fasta)
            expected = None
            for i, change in enumerate(treatments(run)):
                raw = variant(records, change)
                if change in ("swap", "pair"):
                    require(raw != records and raw.keys() == records.keys(), "ineffective ID swap")
                for method in (["legacy", "stable"] if (n+j+i) % 2 == 0 else ["stable", "legacy"]):
                    start = time.perf_counter()
                    query = dest / "query.fa"
                    names = raw if method == "legacy" else canonical(raw)
                    write_query(query, names)
                    prep_s = round(time.perf_counter() - start, 4)
                    filename = f"{catalog}.{change}.{method}.paf"
                    paf = dest / filename
                    with paf.open("wb") as out:
                        timing = timed([mm, *OPTIONS, index, query], dest, out)
                    hashes = dict(query_sha256=sha(query), paf_sha256=sha(paf))
                    if method == "stable":
                        expected = expected or hashes
                        require(hashes == expected, "canonical FASTA or alignment drift")
                    meta["mappings"].append(dict(run=run, catalog=catalog, change=change,
                                                 method=method, prep_s=prep_s, **timing, **hashes))
                    print(run, filename, timing, flush=True)
            if run == FLY and catalog == "full":
                genome = ref.with_name(ref.name.replace("cdna.all", "dna.toplevel"))
                require(sha(genome) == next(r["genome"] for r in rows(EVIDENCE / HOLD)
                                            if r["run"] == run), "fly genome hash")
                paf = dest / "genome.paf"
                flags = [*ev.GENOME_ALIGNMENT_OPTIONS, "-t", THREADS]
                with paf.open("wb") as out:
                    timing = timed([mm, *flags, genome, fasta], dest, out)
                meta["genome"] = dict(**timing, options=flags, paf_sha256=sha(paf))
    save(work / "alignments.json", meta)


def verify_original(work, data, mm):
    """Reproduce each indexed control using the untouched assembly and cDNA FASTAs."""
    meta = read(work / "alignments.json")
    require(sha(mm) == meta["binary"], "changed mapper")
    controls = {(r["run"], r["catalog"]): r["paf_sha256"] for r in meta["mappings"]
                if r["change"] == "original" and r["method"] == "legacy"}
    verified = []
    for run, _, (_, _, ref, _) in libraries(data):
        dest = work / run
        for catalog in ("full", "rep"):
            paf = dest / "direct.paf"
            with paf.open("wb") as out:
                timed([mm, *OPTIONS, ref, dest / (catalog+".fa")], dest, out)
            require(sha(paf) == controls[run, catalog], "direct alignment mismatch")
            verified.append(sha(paf))
            print(run, catalog, "original reproduced", flush=True)
    save(work / "verified.json", verified)


def table(path, data):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def panel(evidence=EVIDENCE):
    """Join by accession. Verify the bridge between Phase 1, crowded recovery and termination."""
    phase = read(evidence / "phase1_completeness.json")
    frag = read(evidence / "v3_fragment_recovery.json")
    term = read(evidence / "v3_termination.json")
    lock = evidence / "phase1_lock.json"
    require(phase["lock_sha256"] == MEASURED_LOCK and sha(lock) == PUBLIC_LOCK
            and frag["phase1"]["lock"] == PUBLIC_LOCK
            and sha(evidence / "v3_fragment_recovery.json") == PUBLIC_FRAGMENT,
            "changed Phase 1 lock or fragment manifest")
    require(sha(evidence / "phase1_completeness.json") ==
            "08581c082b47850fdfb2c6066fac0c7eaf9f7882b8a9ffe7eb0833cd68581250"
            and sha(evidence / "v3_termination.json") ==
            "11e0daf1300dd228fb247b5b0ac949161bada5e4ee6f168619683f943d4780f5",
            "changed panel manifests")
    require(phase["cutoff"]["snapshot_sha256"] == term["snapshot"] == frag["phase1"]["snapshot"]
            and phase["package_sha256"] == term["package"] == frag["phase1"]["package"]
            and phase["tsv_sha256"] == sha(evidence / "phase1_completeness.tsv")
            and term["fragment_evidence"] == frag["tables"]["v3_fragment_recovery.tsv"]["sha256"],
            "inconsistent panel provenance")
    frozen = read(lock)["hashes"]
    for name in ("bench/one_to_one_recovery.py", "bench/evaluate_real_rnaseq_assemblies.py"):
        require(sha(plan.ROOT / name) == frozen[name], "changed benchmark " + name)
    require(sha(Path(plan.__file__)) == "0fea4ce7a45b148aabb6830c0f70ead5014230405aa3917fb021eb45ca263512"
            and sha(plan.ROOT / "bench/phase1_representatives.py") ==
            frag["scoring_sources"]["phase1_representatives.py"], "changed Phase 1 scripts")
    for name, info in (("v3_fragment_panel.tsv", frag), ("v3_termination.tsv", term)):
        require(sha(evidence / name) == info["tables"][name]["sha256"], name)
    runs = phase["species"]
    require(len(runs) == 8 and set(runs) == term["inputs"].keys(), "panel runs")
    source = rows(evidence / "phase1_completeness.tsv")
    bridge = rows(evidence / "v3_fragment_panel.tsv")
    local = rows(evidence / "v3_termination.tsv")
    result = []
    for run in runs:
        old = frag["inputs"][run]
        new = term["inputs"][run]
        require(old["qc"] == phase["qc"][run] and new["mates"] == old["mates_sha256"]
                and new["eligible"] == old["eligible_sha256"] and new["references"] == old["references"],
                "changed library " + run)
        cells = {}
        for tool in plan.TOOLS:
            row, = [r for r in source if r["run"] == run and r["tool"] == tool]
            require(row["status"] == "ok", "unaccepted trial")
            cells[tool] = row
        for build in ("current", "candidate"):
            row, = [r for r in local if r["run"] == run and r["catalog"] == "full"
                    and r["build"] == build]
            cells[build] = row
        for name, row in cells.items():
            if name not in ("candidate", "mintx-v3"):
                tool = "mintx" if name == "current" else name
                link, = [r for r in bridge if r["run"] == run and r["catalog"] == "full"
                         and r["tool"] == tool]
                require(link["fasta_sha256"] == row.get("assembly_sha256", row.get("fasta_sha256"))
                        and all(link[k] == row[k] for k in ("records", "targets", "matches", "partial")),
                        "fragment panel disagreement")
            n, t, m, p = (int(row[k]) for k in ("records", "targets", "matches", "partial"))
            require(t == old["targets"] and min(n-m-p, t-m, p, m) >= 0, "inconsistent counts")
            result.append(dict(run=run, tool=name, records=n, targets=t, matches=m, partial=p,
                               residual=n-m-p, f1_pct=f"{200*m/(n+t):.6f}",
                               duplicates=row.get("duplicates", ""),
                               chimera=row.get("chimera", row.get("chimera_candidates"))))
    return result


def fly_tie(dest, records, tpm):
    """Follow the same oriented sequence through the historical two-label swap."""
    original, swapped = [
        {h["target"]: h for h in ev.parse_paf(dest / f"full.{change}.legacy.paf") if h["query"] == q}
        for change, q in (("original", "tx1962"), ("pair", "tx1963"))]
    h = swapped["FBtr0307760"]
    require(all((a["matches"], a["block"], a["mapq"]) == (1341, 1344, 0)
                for a in [*original.values(), *swapped.values()]), "changed fly tie")
    return dict(sequence_sha256=digest(records["tx1962"].encode()), original=len(original),
                swapped=len(swapped), gained=sorted(swapped.keys()-original.keys()),
                lost=sorted(original.keys()-swapped.keys()), target=h["target"], tpm=tpm[h["target"]],
                length=h["tlen"], span=h["tend"]-h["tstart"])


def partition_row(run, catalog, method, result, *, has_genome):
    """Leave genome counts blank where no genome alignment was made."""
    row = dict(run=run, catalog=catalog, method=method, residual=result.score["residual"], **result.bins)
    for key in ("below", "low", "zero", "missing", "extension", "rna_split", "genome_split",
                "both_split", "multiple", "covered_also_below", "covered_also_split"):
        measured = has_genome or key not in ("genome_split", "both_split")
        row["flag_" + key] = result.overlay[key] if measured else ""
    return row


def report(work, data, out):
    tables = {name: out / f"v3_output_study_{name}.tsv" for name in ("panel", "scores", "partition")}
    manifest = out / "v3_output_study.json"
    for path in (*tables.values(), manifest):
        if os.path.lexists(path):
            raise FileExistsError(f"report destination already exists: {path}")

    assembly, align = read(work / "assembly.json"), read(work / "alignments.json")
    require(assembly["source"] == SOURCE and assembly["mintx"] == "mintx 0.7.0"
            and assembly["args"] == ASSEMBLE, "wrong assembly provenance")
    if "commit" in assembly:  # Public builds have a receipt. Original saved mappings predate it.
        require(assembly["commit"] == PUBLIC_COMMIT and read(work / "build.json") ==
                {key: assembly[key] for key in ("commit", "source", "binary")}, "changed build receipt")
    else:
        require(assembly["binary"] == "fde14bb363cfad9f5e64cf201233ddc12478fbe0e1190a8b668035fd3938c2e1",
                "unrecognized historical build")
    timings = align.pop("mappings")
    require(read(work / "verified.json") == [r["paf_sha256"] for r in timings
            if r["change"] == "original" and r["method"] == "legacy"], "unverified controls")
    by_key = {(r["run"], r["catalog"], r["change"], r["method"]): r for r in timings}
    require(len(by_key) == len(timings), "duplicate measurements")
    scores, partitions = [], []
    for run, pairs, (_, _, ref, quant) in libraries(data):
        dest = work / run
        info = assembly["libraries"][run]
        settings = dict(csv.reader((dest / "report.tsv").read_text().splitlines(), delimiter="\t"))
        info.update({k: settings[k] for k in ("k", "fragment_storage", "high_depth_mode")})
        seqs, genes, tpm, info["reference"] = reference(ref, quant)
        for catalog in ("full", "rep"):
            fasta = dest / (catalog + ".fa")
            require(sha(fasta) == info[catalog] and pairs == info["pairs"], "different inputs")
            records = queries(fasta)
            genome = None
            if run == FLY and catalog == "full":
                info["tie"] = fly_tie(dest, records, tpm)
                paf, flags = dest / "genome.paf", dest / "flags.tsv"
                require(sha(paf) == align["genome"]["paf_sha256"], "changed genome alignments")
                align["genome"].update(ev.chimera_metrics(paf, len(records), flags))
                require(len(set(records.values())) == len(records), "ambiguous genome relabeling")
                genome = {records[row["query"]] for row in rows(flags)}
            stable = None
            for change in treatments(run):
                raw = variant(records, change)
                for method in ("legacy", "stable"):
                    timing = by_key.pop((run, catalog, change, method))
                    names = raw if method == "legacy" else canonical(raw)
                    paf = dest / f"{catalog}.{change}.{method}.paf"
                    require(sha(paf) == timing["paf_sha256"] and timing["query_sha256"] ==
                            digest("".join(f">{q}\n{s}\n" for q, s in names.items()).encode()),
                            "changed query or PAF")
                    if method == "stable":
                        hashes = timing["query_sha256"], timing["paf_sha256"]
                        stable = stable or hashes
                        require(stable == hashes, "unstable mapping")
                    flagged = None if genome is None else {q for q, s in names.items() if s in genome}
                    result = classify(names, paf, seqs, genes, tpm, flagged)
                    if change == "original":
                        if method == "legacy":
                            base = result
                        else:
                            control = result
                        partitions.append(partition_row(run, catalog, method, result,
                                                        has_genome=genome is not None))
                    elif method == "stable":
                        require(result == control, "unstable classification")
                    scores.append(dict(**timing, **result.score, **differences(result, base, seqs)))
            print(run, catalog, "checked", flush=True)
    require(not by_key, "extra mappings")
    meta = dict(assembly=assembly, alignments=align, direct_controls=len(read(work / "verified.json")),
                system=[platform.system(), platform.release(),
                platform.machine(), os.cpu_count()], python=platform.python_version(),
                rustc=subprocess.check_output(["rustc", "-V"], text=True).strip(),
                inputs={name: sha(EVIDENCE / name) for name in (HOLD, "phase1_lock.json", "v3_termination.tsv",
                        "v3_termination.json", "phase1_completeness.tsv", "phase1_completeness.json",
                        "v3_fragment_recovery.json", "v3_fragment_panel.tsv")},
                scripts={name: sha(plan.ROOT / "bench" / name) for name in SCRIPTS}, tables={})
    for name, data_rows in (("panel", panel()), ("scores", scores), ("partition", partitions)):
        path = tables[name]
        table(path, data_rows)
        meta["tables"][path.name] = dict(rows=len(data_rows), sha256=sha(path))
    with manifest.open("xb") as stream:
        stream.write(plan.encode(meta))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("panel").add_argument("tsv", type=Path)
    for action in ("sources", "build"):
        commands.add_parser(action).add_argument("work", type=lambda s: Path(s).resolve(strict=True))
    for action, path in (("assemble", "mintx"), ("align", "minimap2"), ("report", "output_dir")):
        command = commands.add_parser(action)
        for name in ("work", "data", path):
            command.add_argument(name, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    if args.action == "panel":
        table(args.tsv, panel())
    elif args.action == "sources":
        print("base", plan.source_hash(checked_base(args.work / "base")))
    elif args.action == "build":
        build(args.work)
    elif args.action == "assemble":
        assemble(args.work, args.data, args.mintx)
    elif args.action == "align":
        align(args.work, args.data, args.minimap2)
        verify_original(args.work, args.data, args.minimap2)
    else:
        report(args.work, args.data, args.output_dir)


if __name__ == "__main__":
    main()
