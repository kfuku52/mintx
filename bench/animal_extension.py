"""Single-dataset extension using the frozen Phase 1 runner and scoring code."""
import collections
import gzip
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time
import traceback

import phase1_worker as worker
import sample_nested_pairs as sampler
from phase1_plan import IMAGE, LOCK, MODULES, ROOT, SEED, SMALL, TARGET, TOOLS, require, sha


EVIDENCE = Path("evidence")
CURRENT = Path("mintx-current")
REFERENCE_FILES = {"assembly_report.txt", "genomic.gff.gz", "genomic.fna.gz", "rna.fna.gz"}
# SGE task order in animal_node.sh is independent of the panel CLI's order.
TASKS = (("DRR351377", "GCF_000001215.4"), ("SRR2029856", "GCF_052040795.2"),
         ("SRR32903297", "GCF_000001635.27"))


def dataset(task, run, accession):
    require(1 <= task <= len(TASKS) and TASKS[task - 1] == (run, accession), "animal task")
    panel = worker.read(ROOT / "panel.json")
    require(isinstance(panel, list) and len(panel) == len(TASKS), "animal panel size")
    rows = {}
    for row in panel:
        require(isinstance(row, dict) and (row.get("run"), row.get("accession")) in TASKS
                and row["run"] == row.get("run_accession") and row["run"] not in rows
                and row.get("gcf", row["accession"]) == row["accession"]
                and row.get("domain") == "eukaryote" and row.get("library_layout") == "PAIRED"
                and row.get("library_strategy") == "RNA-Seq", "animal panel identity")
        rows[row["run"]] = row
    return dict(rows[run], organism="eukaryote")


def verify(path, expected):
    size = path.stat().st_size
    require(size == int(expected["bytes"]) and size > 0, f"{path} bytes")
    md5 = sampler.digest(path, "md5")
    require(md5 == expected["md5"], f"{path} MD5")
    return dict(name=path.name, bytes=size, md5=md5, sha256=sha(path))


def prepare(row, out, small=SMALL, target=TARGET):
    files, raw = [], []
    for mate in (1, 2):
        prefix = f"r{mate}_"
        path = Path(f"{row['run']}_{mate}.fastq.gz")
        require(Path(row[prefix + "url"]).name == path.name, "mate identity")
        files.append(path)
        raw.append(verify(path, {key: row[prefix + key] for key in ("bytes", "md5")}))

    # ENA totals can include singletons. Count passing pairs and check every
    # spot (including filtered ones) for uniqueness before drawing either set.
    counts = collections.Counter(total=0, passing=0)
    lengths = [collections.Counter(), collections.Counter()]
    for pair in worker.checked_pairs(files, counts, set()):
        for hist, mate in zip(lengths, pair):
            hist[str(mate[1])] += 1
    n = counts["passing"]
    qc = dict(run=row["run"], raw=raw, seed=SEED, lengths=lengths,
              shortfall=max(0, target - n), **counts)
    if n < target:
        return dict(qc, status="shortfall")
    second = collections.Counter()
    sampler.write_nested(worker.checked_pairs(files, second, None), 2, n, out,
                         small, target, SEED, True, dict(qc, status="ok"))
    require(second == counts, "changed FASTQ population")
    return worker.read(out / "qc.json")


def reference(accession):
    meta = worker.read("reference.json")
    require(meta["assembly"] == accession and set(meta["inputs"]) == REFERENCE_FILES,
            "reference identity")
    for filename, expected in meta["inputs"].items():
        name = expected["name"]
        require(name == filename or (name.startswith(accession + "_") and name.endswith("_" + filename)),
                "reference name " + filename)
        require(verify(Path(filename), expected)["sha256"] == expected["sha256"],
                "reference SHA256 " + filename)
    return meta


def fasta_ids(filename):
    # Retain just the identifiers, never a chromosome's sequence.
    with gzip.open(filename, "rt") as stream:
        return {line[1:].split()[0] for line in stream if line.startswith(">")}


def nuclear_ids():
    """Apply cluster/index.py's exclusions to all transcript placements."""
    chromosomes = fasta_ids("genomic.fna.gz")
    require(chromosomes, "empty genome")
    hits = collections.defaultdict(set)
    regions = {}
    with gzip.open("genomic.gff.gz", "rt") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, feature, _, _, _, _, _, tags = line.rstrip().split("\t")
            if feature != "region" and "transcript_id=" not in tags:
                continue
            require(chrom in chromosomes, "unknown GFF sequence " + chrom)
            attrs = dict(item.split("=", 1) for item in tags.split(";") if "=" in item)
            if feature == "region" and attrs.get("gbkey") == "Src":
                regions[chrom] = attrs.get("genome", "unplaced")
            if "transcript_id" in attrs:
                hits[attrs["transcript_id"]].add(chrom)
    with Path("assembly_report.txt").open() as stream:
        rows = (line.rstrip("\r\n").split("\t") for line in stream
                if not line.startswith("#") and line.strip())
        excluded = {fields[6] for fields in rows if fields[7] == "non-nuclear"}
    nuclear_types = {"genomic", "chromosome", "unplaced", "macronuclear", "nuclear"}
    excluded.update(c for c, kind in regions.items() if kind.lower() not in nuclear_types)
    ids = fasta_ids("rna.fna.gz")
    nuclear = sorted(q for q in ids if q in hits and hits[q].isdisjoint(excluded))
    return nuclear, dict(sequences=len(chromosomes), regions=collections.Counter(regions.values()),
                         total_rna=len(ids), nuclear=len(nuclear), unassigned=len(ids - hits.keys()),
                         non_nuclear=sorted(excluded))


def index_reference(accession):
    nuclear, info = nuclear_ids()
    require(len(nuclear) > 100, "too few nuclear transcripts")
    db = Path("db")
    db.mkdir()
    (db / "nuclear.txt").write_text("\n".join(nuclear) + "\n")
    shutil.copyfile(db / "nuclear.txt", EVIDENCE / "nuclear.txt")
    subprocess.run(["salmon", "index", "-t", "rna.fna.gz", "-i", "db/idx", "-p", "4",
                    "--keepDuplicates"], check=True)
    hashes = {str(p.relative_to(db)): sha(p) for p in sorted((db / "idx").rglob("*"))
              if p.is_file() and p.suffix != ".log"}
    require(hashes, "empty Salmon index")
    info.update(assembly=accession, nuclear_sha256=sha(db / "nuclear.txt"), index=hashes)
    worker.save(EVIDENCE / "index.json", info)
    return info


def retain(tool, dest, record):
    # Never move the whole result directory. Even a crashed runner may have
    # left its entire working set there.
    result = Path("result")
    for name in ("metrics/assembler_resources.tsv", "metadata/assembler_commands.json",
                 f"logs/assemblers/{tool}.log", f"metrics/tool-artifacts/{tool}/{tool}.report.tsv"):
        path = result / name
        if path.is_file():
            path.rename(dest / path.name)
    fa = result / "assemblies" / (tool + ".fa")
    if record["status"] == "ok":
        fa.rename(dest / fa.name)  # worker.assemble already verified the FASTA
    elif record["status"] == "error" and fa.is_file() and (dest / "assembler_commands.json").is_file():
        # A scoring exception can follow a successful assembly.
        metrics, = worker.read(dest / "assembler_commands.json")
        if (metrics["status"] == "ok" and metrics["tool"] == tool
                and sha(fa) == metrics["assembly_sha256"]):
            fa.rename(dest / fa.name)


def trials(plan, row, ref, mates, qc, provenance):
    statuses = {}
    for tool in TOOLS:
        print("trial", tool)
        dest = EVIDENCE / tool
        dest.mkdir()
        require(not Path("result").exists() and not Path("trial-3").exists(), "stale trial")
        try:
            record = worker.assemble(plan, row, ref, tool, 3, mates, qc)
        except Exception as exc:
            traceback.print_exc()
            record = dict(status="error", error=repr(exc), trial=3, warmup=False)
        try:
            retain(tool, dest, record)
        except Exception as exc:
            traceback.print_exc()
            record.update(status="error", retention_error=repr(exc))
        worker.save(dest / "report.json", dict(record, tool=tool, **provenance))
        statuses[tool] = record["status"]
        # Phase 1 uses fixed relative output paths. Only recycle disposable
        # directories on the checked /bench mount, never inputs or evidence.
        for path in map(Path, ("trial-3", "result", "tmp")):
            if path.exists():
                shutil.rmtree(path)
        Path("tmp").mkdir()
    return statuses


def mates_for(depth):
    return [Path(f"reads/{depth}_{i}.fq") for i in (1, 2)]


def current_commands(depth):
    """Selection recovery protocol. Output options also define the archive allowlist."""
    left, right = mates_for(depth)
    outputs = {"-o": "full.fa", "--component-confidence": "confidence.tsv",
               "--representatives": "rep.fa", "--representative-map": "map.tsv", "--report": "report.tsv"}
    if depth == TARGET:
        outputs["--quant-out"] = "quant.tsv"
    yield ["assemble", "--threads", "4", "--organism", "eukaryote", "--genetic-code", "1",
           "--orf-starts", "atg", "--high-depth", "auto", "--fragment-storage", "auto",
           "-1", str(left.absolute()), "-2", str(right.absolute())], outputs
    select = ["select", "--transcripts", "full.fa", "--support", "confidence.tsv",
              "--coding-map", "map.tsv", "--assembly-report", "report.tsv"]
    modes = ("protein", "supported") if depth == TARGET else ("protein",)
    for mode in modes:
        counts = ["--fragment-counts", "quant.tsv"] if mode == "supported" else []
        for recovery in ("off", "balanced", "sensitive"):
            flags = [] if recovery == "off" else ["--recovery", recovery]
            name = f"{mode}-{recovery}"
            yield select + counts + flags, {"--ranking": name + ".tsv", "-o": name + ".fa"}


def current_step(work, args, outputs, timeout):
    command = [str(CURRENT.absolute()), *args]
    for option, name in outputs.items():
        command.extend([option, name])
    step = dict(command=command, status="error")
    try:
        before = os.times()
        start = time.perf_counter()
        try:
            step["returncode"] = subprocess.run(command, cwd=work, timeout=timeout).returncode
        finally:
            step["seconds"] = time.perf_counter() - start
            after = os.times()
            step["cpu_seconds"] = (after.children_user - before.children_user
                                   + after.children_system - before.children_system)
        require(step["returncode"] == 0, f"{args[0]} exited {step['returncode']}")
        for name in outputs.values():
            path = work / name
            require(not path.is_symlink() and path.is_file() and path.stat().st_size, f"missing or empty {name}")
        step.update(status="ok", sha256={name: sha(work / name) for name in outputs.values()})
    except Exception as exc:
        traceback.print_exc()
        step["error"] = repr(exc)
    return step


def current_runs(plan, qc, binary):
    statuses = {}
    for depth in (TARGET, SMALL):
        work = Path(f"current-{depth}")
        dest = EVIDENCE / "current" / str(depth)
        report = dict(depth=depth, binary=binary, cwd=str(work), commands=[], status="ok",
                      sample_sha256=qc["samples"][str(depth)]["sha256"])
        try:
            dest.mkdir(parents=True)
            work.mkdir()
            for args, outputs in current_commands(depth):
                step = current_step(work, args, outputs, plan["tool_minutes"] * 60)
                report["commands"].append(step)
                if step["status"] != "ok":
                    report["status"] = "error"
                    if args[0] == "assemble":
                        break  # Selections at this depth depend on the assembly.
            for step in report["commands"]:
                for name in step.get("sha256", {}):
                    (work / name).rename(dest / name)
        except Exception as exc:
            traceback.print_exc()
            report.update(status="error", error=repr(exc))
        try:
            worker.save(dest / "report.json", report)
        except OSError:
            traceback.print_exc()
            report["status"] = "error"
        statuses[str(depth)] = report["status"]
    return statuses


def benchmark(plan, row, job):
    shutil.copyfile("reference.json", EVIDENCE / "reference.json")
    meta = reference(row["accession"])
    qc = prepare(row, Path("reads"))
    worker.save(EVIDENCE / "qc.json", qc)
    require(qc["status"] == "ok", f"only {qc['passing']} passing pairs")
    depth = job.get("depth", TARGET)
    mates = mates_for(depth)
    current = current_runs(plan, qc, job["current"]) if depth == SMALL else {}
    ref = dict(reference=meta, annotation=index_reference(row["accession"]))
    expression = worker.expression(row, ref, mates)
    shutil.copyfile("eligible.json", EVIDENCE / "eligible.json")
    worker.save(EVIDENCE / "input.json", dict(
        sample=row, depth=depth, expression=expression, job_sha256=sha(EVIDENCE / "job.json"),
        reference_sha256=sha("reference.json"), index_sha256=sha(EVIDENCE / "index.json"),
        qc_sha256=sha(EVIDENCE / "qc.json")))
    provenance = dict(run=row["run"], accession=row["accession"], job_id=job["job_id"], depth=depth,
                      cpu_model=job["cpu_model"], input_sha256=sha(EVIDENCE / "input.json"))
    # The frozen worker uses TARGET for both mate hashes and remap denominators.
    previous = worker.TARGET
    try:
        worker.TARGET = depth
        statuses = trials(plan, row, ref, mates, qc, provenance)
    finally:
        worker.TARGET = previous
    ok = all(status == "ok" for status in (*statuses.values(), *current.values()))
    samples = {size: sample["sha256"] for size, sample in qc["samples"].items()}
    worker.save(EVIDENCE / "report.json", dict(provenance, trials=statuses, sample_sha256=samples,
                                               current=current, status="ok" if ok else "failed"))
    return 0 if ok else 1


def log_command(event, args):
    # Include index, quantification, runner, alignment and remapping commands
    # from the unmodified worker in node.log. Never print the environment.
    if event == "subprocess.Popen":
        print("$", shlex.join(map(str, args[1])))


def job_settings(extra):
    if not extra:
        return dict(mode="base", depth=TARGET)
    require(len(extra) == 2 and extra[0] == "nested", "animal mode")
    require(sha(CURRENT) == extra[1], "current MinTx SHA256")
    version = subprocess.check_output([str(CURRENT.absolute()), "--version"], text=True, timeout=20).strip()
    require(version == "mintx 0.7.2", "current MinTx version")
    return dict(mode="nested", depth=SMALL, current=dict(sha256=extra[1], version=version))


def main():
    phase, task, run, accession, job_id, code_sha, *extra = sys.argv[1:]
    worker.check_mounts(Path("/proc/self/mountinfo").read_text())
    require(Path.cwd() == Path("/bench") and ROOT == Path("/project")
            and os.environ["HOME"] == "/localhome" and os.environ["TMPDIR"] == "/bench/tmp"
            and Path("tmp").stat().st_dev == Path.cwd().stat().st_dev, "wrong workspace")
    row = dataset(int(task), run, accession)
    plan = worker.read(LOCK)
    require(plan["image_sha256"] == IMAGE and plan["methods"] == list(TOOLS)
            and plan["target"] == TARGET and plan["seed"] == SEED and plan["tool_minutes"] == 180,
            "Phase 1 settings")
    for path in MODULES:
        require(sha(ROOT / path) == plan["hashes"][path], "changed " + path)
    sys.addaudithook(log_command)
    cpu = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.startswith("model name"))
    job = dict(run=run, accession=accession, task=int(task), job_id=job_id, cpu_model=cpu, code_sha256=code_sha,
               image_sha256=IMAGE, lock_sha256=sha(LOCK), panel_sha256=sha(ROOT / "panel.json"),
               versions=worker.tools(plan), external=plan["external"], tool_minutes=plan["tool_minutes"],
               **job_settings(extra))
    if phase == "isolation":
        worker.save(EVIDENCE / "job.json", job)
        print("isolation and tools checked", run)
        return 0
    require(phase == "run" and worker.read(EVIDENCE / "job.json") == job, "job changed during staging")
    return benchmark(plan, row, job)


if __name__ == "__main__":
    sys.exit(main())
