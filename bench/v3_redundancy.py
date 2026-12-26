"""Paired local 0.7.0 reassembly of verified Phase 1 inputs. See docs/v3_redundancy.md."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import time

import phase1_panel as panel
from phase1_panel import campaign, p, plan, r, require, sha

RUNS = ("SRR32097004", "SRR32251897", "SRR9945457", "DRR191208",
        "SRR10584696", "SRR14352896", "SRR24874357", "SRR31059543")
# The two largest absolute inference-time differences, one in each direction.
RECHECK = ("SRR10584696", "SRR14352896")
BASE = "69f10519fb4e134c2a0ec9cbcc28ca21d6bef19037b52b876cc2c6a6f1568bba"
OUTPUTS = ("full.fa", "rep.fa", "map.tsv", "confidence.tsv", "report.tsv")


def frozen(work):
    require(sha(work/"code.tgz") == campaign.PACKAGE and
            sha(work/"pkg/bench/phase1_worker.py") == sha(plan.ROOT/"bench/phase1_worker.py"),
            "changed frozen package or worker")
    for name in [plan.REFERENCES, *plan.MODULES]:
        require(sha(work/"pkg"/name) == p.FROZEN["hashes"][name], name)
    sys.path.insert(0, str(work/"pkg/bench"))
    import phase1_worker
    return phase1_worker


def prepare(work, runs):
    state = panel.cutoff(p.snapshot(limit=panel.LIMIT))
    r.package(work)
    prepare_inputs(work, runs, state)


def prepare_inputs(work, runs, state):
    worker = frozen(work)
    for run in runs:
        dest = work/run
        dest.mkdir(exist_ok=True)
        kind = "bacteria" if run in p.BACTERIA else "completeness"
        path = p.EVIDENCE/f"phase1_{kind}.tsv"
        info = r.read(path.with_suffix(".json"))
        require(sha(path) == info["tsv_sha256"], "changed parent table")
        if run in p.BACTERIA:
            info["qc"] = {run: info["inputs"][run]["qc"]}
        with path.open() as f:
            parent, = [x for x in csv.DictReader(f, delimiter="\t")
                       if x["tool"] == "mintx-v3" and x["run"] == run]
        qc, header = r.eligible_targets(state["receipts"], run, info, dest)
        report, commands = r.verify_parent(state["receipts"], parent, info, dest, qc=qc)
        refs = r.references(work, run)
        r.sampled_mates(work, worker, run, report)
        source = dict(qc=report["qc"], expression=header["expression"], refs=refs, commands=commands,
                      receipt=campaign.digest(state["receipts"]["qc-"+run]))
        (dest/"input.json").write_bytes(plan.encode(source))


def validate(dest, run):
    data = r.read(dest/"input.json")
    qc, expr = data["qc"], data["expression"]
    require(qc["raw"] == p.SAMPLES[run]["raw"] and qc["run"] == run and qc["seed"] == plan.SEED
            and qc["status"] == "ok" and qc["total"] == qc["passing"] >= plan.TARGET
            and sha(dest/"eligible.json") == expr["eligible_sha256"], "changed input metadata")
    ids = r.read(dest/"eligible.json")
    require(ids == sorted(set(ids)) and len(ids) == expr["eligible"] > 0, "eligible IDs")
    for name, digest in data["refs"].items():
        require(sha(dest/name) == digest, "changed reference")
    mates = [dest/"reads"/f"{plan.TARGET}_{i}.fq" for i in (1, 2)]
    require(list(map(sha, mates)) == qc["samples"][str(plan.TARGET)]["sha256"], "changed 5M reads")
    return mates


def assemble(work, run, label, repeat=""):
    dest = work/run
    binary = work/label
    out = dest/(label+repeat)
    out.mkdir(exist_ok=True)
    full, rep, mapping, confidence, report = [out/name for name in OUTPUTS]
    require(subprocess.check_output([binary, "--version"]).strip() == b"mintx 0.7.0", "wrong build")
    digest = sha(binary)
    mates = validate(dest, run)
    args = [binary, *r.organism_args(r.OPTIONS, run), "--scratch-dir", out, "-1", mates[0],
            "-2", mates[1], "-o", full, "--report", report, "--component-confidence", confidence,
            "--representatives", rep, "--representative-map", mapping]
    if run in p.BACTERIA:
        args.extend(["--genetic-code", "11"])
    start = time.monotonic()
    pid = os.posix_spawn(binary, list(map(str, args)), os.environ)
    _, status, usage = os.wait4(pid, 0)
    seconds = round(time.monotonic()-start, 4)
    require(os.waitstatus_to_exitcode(status) == 0 and digest == sha(binary), "assembly failed or changed")
    with report.open() as f:
        stats = dict(csv.reader(f, delimiter="\t"))
    n = r.subset(full, rep, mapping, sha(full), int(stats["output_records"]))
    require(n == int(stats["representative_records"]) and stats["threads"] == "4"
            and stats["input_records"] == str(2*plan.TARGET)
            and stats["organism"] == p.SAMPLES[run]["organism"]
            and stats["genetic_code"] == ("11" if run in p.BACTERIA else "1"), "assembly report")
    measurement = dict(seconds=seconds, rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
                       binary_sha256=digest, outputs={name: sha(out/name) for name in OUTPUTS},
                       input_sha256=sha(dest/"input.json"))
    if repeat:
        compare(measurement, r.read(dest/label/"measurement.json"))
    (out/"measurement.json").write_bytes(plan.encode(measurement))
    print(run, label, seconds, measurement["rss_bytes"], stats["output_records"], n, flush=True)


def compare(repeat, first):
    require(all(first[k] == repeat[k] for k in ("binary_sha256", "input_sha256")) and
            all(first["outputs"][k] == repeat["outputs"][k] for k in OUTPUTS if k != "report.tsv"),
            "changed input, build or deterministic output on repeat")


def stages(out, measurement):
    require(sha(out/"report.tsv") == measurement["outputs"]["report.tsv"], "changed report")
    with (out/"report.tsv").open() as f:
        stats = dict(csv.reader(f, delimiter="\t"))
    return {k: int(v) for k, v in stats.items() if k.endswith("_ms")}


def scorers(work, binary):
    """Use one native build for both sides, including the legacy importer fix."""
    require(subprocess.check_output([binary, "--version"]).strip() == b"mintx 0.7.0", "scorer version")
    profiles = {}
    for db in (p.EUK_DB, p.BACTERIAL_DB):
        path = work/f"{db.name}.{db.date}.tar.gz"
        require(sha(path) == db.sha256, "lineage archive")
        with tarfile.open(path) as tf:
            ids = [Path(m.name).stem for m in tf if m.name.endswith(".hmm")]
        require(len(set(ids)) == len(ids) == db.n, "marker inventory")
        subprocess.run([binary, "db", "ensure", "completeness", "--lineage", path,
                        "--db-dir", work/"db", "--no-auto-download-db"], check=True)
        profiles[db] = path, set(ids)
    require(sha(work/panel.INDEX) == panel.INDEX_SHA, "bacterial index differs from Phase 1")
    return profiles


def native(work, binary, profiles, run, fasta, n):
    code = 11 if run in p.BACTERIA else 1
    lineage, ids = profiles[p.BACTERIAL_DB if code == 11 else p.EUK_DB]
    summary, markers = fasta.with_suffix(".summary"), fasta.with_suffix(".markers")
    cmd = p.native_command(work, lineage, fasta, code, summary, markers)
    subprocess.run([binary, *cmd[1:]], check=True)
    # The published recount checks the exact release as well as the v2
    # estimator, inventory, statuses, percentages and transcript count.
    previous = p.VERSION
    try:
        p.VERSION = "0.7.0"
        with summary.open() as s, markers.open() as m:
            full, = csv.DictReader(s, delimiter="\t")
            result = p.recount(full, csv.DictReader(m, delimiter="\t"), ids, code, n)
    finally:
        p.VERSION = previous
    return {k: result[k] for k in ("C", "D", "n")} | dict(summary_sha256=sha(summary), marker_sha256=sha(markers))


def quality(worker, mm, run, dest, fasta):
    expr = r.read(dest/"input.json")["expression"]
    if run in p.BACTERIA:
        ref = r.read(dest.parent/"pkg"/plan.REFERENCES)["samples"][p.SAMPLES[run]["position"]-1]
        q, trace = panel.bacterial_quality(worker, mm, fasta, dest, ref["annotation"]["circular"], expr)
        panel.cds_fields(q, expr, remapped=False)
        return dict(records=q["records"], short=q["short"], targets=q["eligible"], cds=q["recovered"],
                    short_targets=expr["short_cds"], short_hits=q["short_cds_recovered"],
                    chimera=q["chimera_candidates"], genome_paf_sha256=q["genome_paf_sha256"],
                    recovered_sha256=trace["recovered_ids_sha256"])

    eligible = set(r.read(dest/"eligible.json"))
    lengths = [len(s) for _, _, s in worker.ev.read_fasta(fasta)]
    small = {k for k, _, s in worker.ev.read_fasta(dest/"rna.fna.gz") if len(s) < 500} & eligible
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        rna, genome = Path(tmp)/"rna.paf", Path(tmp)/"genomic.paf"
        for name, options, paf in [("rna", worker.ev.REFERENCE_ALIGNMENT_OPTIONS, rna),
                                   ("genomic", worker.ev.GENOME_ALIGNMENT_OPTIONS, genome)]:
            worker.redirect([mm, *options, "-t", "4", dest/(name+".fna.gz"), fasta], paf)
        q = worker.euk_metrics(rna, genome, eligible, len(lengths))
        row = p.quality_fields(dict(q, records=len(lengths)), len(eligible), remapped=False)
        return dict(records=len(lengths), short=sum(n < 300 for n in lengths), targets=len(eligible),
                    matches=row["matches"], bi90_f1_pct=row["f1"], partial=q["partial"],
                    short_targets=len(small), short_hits=worker.oto.summarize(rna, small)["bi90"]["one_to_one"],
                    chimera=row["chimera_candidates"], rna_paf_sha256=sha(rna), genome_paf_sha256=sha(genome))


def score(work, runs, labels, binary):
    worker = frozen(work)
    mm = work/"minimap2-2.31/minimap2"
    require(sha(work/"mm.tar.gz") == panel.l.MM_SOURCE and
            subprocess.check_output([mm, "--version"]).strip() == r.MM.encode(), "minimap2 release")
    profiles = scorers(work, binary)
    tools = dict(scorer_sha256=sha(binary), minimap2_sha256=sha(mm))
    rows = []
    for run in runs:
        dest = work/run
        validate(dest, run)
        for label in labels:
            out = dest/label
            measurement = r.read(out/"measurement.json")
            require(measurement["input_sha256"] == sha(dest/"input.json") and
                    measurement["binary_sha256"] == sha(work/label) and
                    measurement["outputs"] == {k: sha(out/k) for k in OUTPUTS}, "changed measurement")
            with (out/"report.tsv").open() as f:
                stats = dict(csv.reader(f, delimiter="\t"))
            for kind, key in (("full", "output_records"), ("rep", "representative_records")):
                fasta = out/(kind+".fa")
                n = int(stats[key])
                metrics = quality(worker, mm, run, dest, fasta)
                markers = native(work, binary, profiles, run, fasta, n)
                digest = sha(fasta)
                require(n == metrics["records"] and digest == measurement["outputs"][fasta.name],
                        "changed catalog")
                row = dict(run=run, build=label, catalog=kind, **metrics, **markers, fasta_sha256=digest)
                if kind == "full":
                    row.update(seconds=measurement["seconds"], rss_bytes=measurement["rss_bytes"],
                               contained=int(stats.get("filtered_contained_records", 0)),
                               weak_variant=int(stats.get("filtered_weak_variant_records", 0)),
                               incomplete=int(stats["filtered_incomplete_records"]))
                rows.append(row)
                print(run, label, kind, *[v for k, v in row.items() if not k.endswith("sha256") and
                      k not in ("run", "build", "catalog")], flush=True)
            (out/"scores.json").write_bytes(plan.encode(dict(tools=tools, rows=rows[-2:])))
    require(sha(binary) == tools["scorer_sha256"] and sha(mm) == tools["minimap2_sha256"], "tools changed")
    return rows


BUILDS = ("baseline", "updated")
FIELDS = """run build catalog records bases short targets partial matches bi90_f1_pct cds short_targets short_hits
            chimera C D n contained weak_variant incomplete seconds rss_bytes repeat_seconds repeat_rss_bytes
            recheck_seconds recheck_rss_bytes
            fasta_sha256 rna_paf_sha256 genome_paf_sha256 recovered_sha256 summary_sha256 marker_sha256""".split()
FILES = [
    "bench/test_v3_redundancy.py", "bench/v3_redundancy.py",
    "crates/mintx-v3/src/completeness_profile.rs", "crates/mintx-v3/src/filters.rs",
    "crates/mintx-v3/src/lib.rs", "crates/mintx-v3/src/paths.rs",
    "crates/mintx-v3/src/redundancy.rs", "crates/mintx-v3/src/representatives.rs",
    "docs/completeness.md", "docs/evidence/v3_redundancy.json", "docs/evidence/v3_redundancy.tsv",
    "docs/guide.md", "docs/v3.md", "docs/v3_redundancy.md",
    "src/assembler.rs", "tests/cli_completeness.rs", "tests/cli_v3.rs",
]


def report(work):
    files = plan.source_files()
    base = {k: sha(work/"base"/k) for k in files if (work/"base"/k).is_file()}
    require(plan.source_hash(base) == BASE, "baseline tree")
    inputs, rows = {}, []
    binaries = {k: sha(work/k) for k in BUILDS}
    tools = dict(scorer_sha256=sha(work/"scorer"), minimap2_sha256=sha(work/"minimap2-2.31/minimap2"))
    for run in RUNS:
        dest = work/run
        validate(dest, run)
        data = r.read(dest/"input.json")
        qc = data["qc"]
        row = p.SAMPLES[run]
        inputs[run] = dict(group=row["group"], reference_comparison=row["reference_comparison"],
                           accession=row["accession"], references=data["refs"],
                           raw_sha256=[mate["sha256"] for mate in qc["raw"]],
                           mates_sha256=qc["samples"][str(plan.TARGET)]["sha256"],
                           eligible_sha256=data["expression"]["eligible_sha256"],
                           eligible=data["expression"]["eligible"], qc_receipt_sha256=data["receipt"],
                           command_sha256=data["commands"], builds={})
        for label in BUILDS:
            out = dest/label
            scores = r.read(out/"scores.json")
            first = r.read(out/"measurement.json")
            repeat = r.read(dest/(label+"-repeat")/"measurement.json")
            compare(repeat, first)
            require(scores["tools"] == tools and first["binary_sha256"] == binaries[label] and
                    first["input_sha256"] == sha(dest/"input.json") and
                    all(sha(out/k) == first["outputs"][k] for k in OUTPUTS), "changed measurement")
            inputs[run]["builds"][label] = dict(
                map_sha256=sha(out/"map.tsv"), confidence_sha256=sha(out/"confidence.tsv"),
                first=stages(out, first), repeat=stages(dest/(label+"-repeat"), repeat))
            for kind, result in zip(("full", "rep"), scores["rows"], strict=True):
                fasta = out/(kind+".fa")
                require((result["run"], result["build"], result["catalog"]) == (run, label, kind)
                        and result["targets"] == inputs[run]["eligible"]
                        and result["fasta_sha256"] == sha(fasta), "mismatched score")
                with fasta.open("rb") as f:
                    result["bases"] = sum(len(line.rstrip()) for line in f if not line.startswith(b">"))
                if kind == "full":
                    with (out/"report.tsv").open() as f:
                        stats = dict(csv.reader(f, delimiter="\t"))
                    require(result["bases"] == int(stats["output_bases"]), "full catalog bases")
                    result.update(repeat_seconds=repeat["seconds"], repeat_rss_bytes=repeat["rss_bytes"])
                    if run in RECHECK:
                        check_dir = dest/(label+"-recheck")
                        check = r.read(check_dir/"measurement.json")
                        compare(check, first)
                        inputs[run]["builds"][label]["recheck"] = stages(check_dir, check)
                        result.update(recheck_seconds=check["seconds"], recheck_rss_bytes=check["rss_bytes"])
                rows.append(result)
    table = work/"v3_redundancy.tsv"
    with table.open("w") as out:
        writer = csv.DictWriter(out, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    meta = dict(files=FILES, baseline_commit="0a7eeea50f6bf657c0e50ecd3f093915bfd9682a",
                version="0.7.0", source_sha256=dict(baseline=BASE, updated=plan.source_hash(files)),
                cargo_lock_sha256=sha(plan.ROOT/"Cargo.lock"),
                worker_sha256=sha(work/"pkg/bench/phase1_worker.py"),
                driver_sha256=sha(Path(__file__)),
                binaries_sha256=binaries, **tools, campaign=campaign.RUN, snapshot_sha256=panel.SNAPSHOT,
                lock_sha256=p.LOCK_SHA, package_sha256=campaign.PACKAGE, seed=plan.SEED,
                pairs=plan.TARGET, threads=4, minimap2=r.MM, minimap2_source_sha256=panel.l.MM_SOURCE,
                estimator=p.ESTIMATOR, lineages=[db._asdict() for db in [p.EUK_DB, p.BACTERIAL_DB]],
                bacterial_index_sha256=sha(work/panel.INDEX), inputs=inputs, tsv_sha256=sha(table))
    table.with_suffix(".json").write_bytes(plan.encode(meta))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "assemble", "repeat", "score", "report"])
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(not work.is_relative_to(plan.ROOT) and not work.stat().st_mode & 0o077,
            "use private external scratch")
    if args.action == "prepare":
        prepare(work, RUNS)
    elif args.action == "score":
        score(work, RUNS, BUILDS, work/"scorer")
    elif args.action == "report":
        report(work)
    elif args.action == "assemble":
        for label in BUILDS:
            for run in RUNS:
                assemble(work, run, label)
    else:
        for i, run in enumerate(RUNS):
            for label in (BUILDS if i % 2 else reversed(BUILDS)):
                assemble(work, run, label, repeat="-repeat")
        recheck(work)


def recheck(work):
    for run in RECHECK:
        for label in (reversed(BUILDS) if RUNS.index(run) % 2 else BUILDS):
            assemble(work, run, label, repeat="-recheck")


if __name__ == "__main__":
    main()
