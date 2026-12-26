"""Offline short and low-expression study on the four recovery libraries."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from collections import defaultdict

if __package__:
    from . import evaluate_real_rnaseq_assemblies as ev
    from . import low_bridge_retry, low_expression_stages, one_to_one_recovery
    from . import selection_recovery, transcript_output
else:
    import evaluate_real_rnaseq_assemblies as ev
    import low_bridge_retry, low_expression_stages, one_to_one_recovery
    import selection_recovery, transcript_output

MANIFEST = Path(__file__).resolve().parents[1] / "docs/evidence/recovery_inputs.tsv"
FLY = "SRR27930027"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(root, row):
    run = row["run"]
    if run == FLY:
        data = root / "dec19-isoforms"
        reads = data / "fly150"
        files = dict(r1=reads / "reads_1.fq.gz", r2=reads / "reads_2.fq.gz",
                     reference=data / "flyref/Drosophila_melanogaster.BDGP6.54.cdna.all.fa",
                     salmon=reads / "salmon/quant.sf")
    else:
        reads = root / "graph-ablation-20261225/inputs" / run
        files = dict(r1=reads / "r1.fq", r2=reads / "r2.fq", reference=reads / "templates.fa",
                     salmon=root / "shirokane-v3-busco-20261220/input" / run / "quant.sf")
    for name, path in files.items():
        if sha(path) != row[name]:
            raise ValueError(f"{run} {name} digest mismatch")
    eligible, low = selection_recovery.read_targets(None, files["salmon"])
    digest = hashlib.sha256(json.dumps(sorted(eligible)).encode()).hexdigest()
    if len(eligible) != int(row["eligible"]) or digest != row["eligible_sha256"]:
        raise ValueError(f"{run} eligible target mismatch")
    lengths, genes = ev.read_reference_transcripts(files["reference"])
    if not eligible <= lengths.keys():
        raise ValueError(f"{run} unknown eligible target")
    short = {t for t in eligible if lengths[t] < 500}
    return files, genes, dict(all=eligible, short=short, low=low, both=short & low)


def libraries(root):
    with MANIFEST.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for row in rows:
        yield row, *verify(root, row)


def align(mm, reference, query):
    paf = query.with_suffix(".paf")
    with paf.open("wb") as out, query.with_suffix(".log").open("wb") as log:
        subprocess.run([mm, "-t", "2", *ev.REFERENCE_ALIGNMENT_OPTIONS, reference, query],
                       stdout=out, stderr=log, check=True)
    return paf


def timed(command, log_path):
    with log_path.open("wb") as log:
        start = time.monotonic()
        with subprocess.Popen(command, stderr=log, stdout=log) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        wall = time.monotonic() - start
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, command)
    rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    return dict(wall_s=round(wall, 4), cpu_s=round(usage.ru_utime + usage.ru_stime, 4),
                rss_bytes=rss)


def assemble(binary, dest, files, row):
    dest.mkdir()
    command = [binary, "assemble", "--threads", "2", "--organism", "eukaryote",
               "-1", files["r1"], "-2", files["r2"], "-o", dest / "full.fa",
               "--scratch-dir", dest, "--filtered", dest / "filtered.fa",
               "--report", dest / "report.tsv", "--component-confidence", dest / "confidence.tsv",
               "--representatives", dest / "rep.fa", "--representative-map", dest / "map.tsv",
               "--gfa", dest / "graph.gfa"]
    usage = timed(command, dest / "assemble.log")
    report = dict(csv.reader((dest / "report.tsv").read_text().splitlines(), delimiter="\t"))
    if (int(report["input_records"]) != 2 * int(row["pairs"])
            or report["organism"] != "eukaryote" or report["threads"] != "2"):
        raise ValueError("unexpected library or settings")
    return dict(**usage, inference_ms=int(report["inference_ms"]))


def probe(mm, reference, dest):
    # Audit sources separately. Segment and rejected-walk hits are opportunities,
    # never additional records in the catalog used for scoring.
    with (dest / "graph.gfa").open() as gfa, (dest / "segments.fa").open("w") as out:
        for line in gfa:
            if line.startswith("S\t"):
                _, name, seq, *_ = line.split("\t")
                if len(seq) >= 90:
                    out.write(f">{name}\n{seq}\n")
    for source in ("full", "filtered", "segments"):
        align(mm, reference, dest / (source + ".fa"))


def diagnose(dest, groups):
    used = set()
    with (dest / "graph.gfa").open() as gfa:
        for line in gfa:
            if line.startswith("P\t"):
                used.update(node[:-1] for node in line.split("\t")[2].split(","))
    evidence = defaultdict(set)
    for source in ("full", "filtered", "segments"):
        for h in ev.parse_paf(dest / (source + ".paf")):
            t = h["target"]
            if t not in groups["all"] or h["identity"] < .95 or h["block"] < 100:
                continue
            qcov = (h["qend"] - h["qstart"]) / h["qlen"]
            tcov = (h["tend"] - h["tstart"]) / h["tlen"]
            if min(qcov, tcov) >= .90:
                evidence[source].add(t)
                if source == "filtered" and h["query"].startswith("filtered_depth_"):
                    evidence["filtered_depth"].add(t)
                if source == "segments" and h["query"] in used:
                    evidence["used"].add(t)
            if source == "full":
                if qcov >= .90 and tcov >= .80:
                    evidence["near"].add(t)
                if tcov >= .90:
                    evidence["overhang"].add(t)
    evidence["unused"] = evidence["segments"] - evidence["used"]
    fields = ("near", "overhang", "filtered", "filtered_depth", "segments", "unused")
    for name, group in groups.items():
        missed = group - evidence["full"]
        yield dict(group=name, edges=len(group) - len(missed),
                   **{k: len(missed & evidence[k]) for k in fields})


def assigned_targets(graph):
    """Use the existing deterministic tie rule on independent components for speed."""
    reverse = defaultdict(set)
    for q, targets in graph.items():
        for t in targets:
            reverse[t].add(q)
    seen = set()
    assigned = set()
    for start in graph:
        if start in seen:
            continue
        component = {}
        targets = set()
        todo = [start]
        while todo:
            q = todo.pop()
            if q in seen:
                continue
            seen.add(q)
            component[q] = graph[q]
            for t in graph[q] - targets:
                targets.add(t)
                todo.extend(reverse[t])
        rows = [dict(target=t, edge=True) for t in targets]
        n = one_to_one_recovery.matching_size(component)
        low_expression_stages.assign_edges(rows, component, n)
        assigned.update(r["target"] for r in rows if r["assignment"] == "matched")
    if len(assigned) != one_to_one_recovery.matching_size(graph):
        raise ValueError("component assignments disagree with global matching")
    return assigned


def separate_matches(graph, groups, matched):
    """Restrict only the target side. Bounds over global maxima follow low_expression_paths."""
    def maximum(targets):
        return one_to_one_recovery.matching_size(
            {q: ts & targets for q, ts in graph.items() if not ts.isdisjoint(targets)})

    for name in ("short", "low", "both"):
        targets = groups[name]
        yield dict(group=name, eligible=len(targets), separate=maximum(targets),
                   assigned=len(matched & targets),
                   minimum=len(matched) - maximum(groups["all"] - targets))


def score(assembly, paf, genes, groups, *, separate=False):
    lengths = transcript_output.lengths_of(assembly)
    hits = transcript_output.collect_hits(lengths, paf, set(genes), groups["all"])
    matched = assigned_targets(hits.graph)
    edges = {t for ts in hits.graph.values() for t in ts}
    n, records, eligible = len(matched), len(lengths), len(groups["all"])
    stringent = one_to_one_recovery.matching_size(hits.stringent)
    original = one_to_one_recovery.summarize(paf, groups["all"])
    if (n, stringent) != (original["bi90"]["one_to_one"], original["bi95"]["one_to_one"]):
        raise ValueError("disagreement with frozen one-to-one scoring")
    # Only use the cDNA split proxy here. Cohort matching uses the same graph as bi90.
    audit, _, _ = low_bridge_retry.audit_hits(paf, genes, groups["all"], set(), {}, set(), 0)
    stats = dict(records=records, lt300=sum(k < 300 for k in lengths.values()),
                 lt500=sum(k < 500 for k in lengths.values()), partial=len(hits.partial),
                 split=audit["base_split"], split5=audit["base_split5"],
                 bi95=stringent,
                 precision_pct=round(100*n/records, 6), recall_pct=round(100*n/eligible, 6),
                 f1_pct=round(200*n/(eligible+records), 6))
    if separate:
        stats["cohorts"] = list(separate_matches(hits.graph, groups, matched))
    return stats, matched, edges


def catalog_check(dest):
    """Verify ordered selection and measure the first library's suspect end word."""
    parent = {q: seq for q, _, seq in ev.read_fasta(dest / "full.fa")}
    reps = {q: seq for q, _, seq in ev.read_fasta(dest / "rep.fa")}
    if list(reps.items()) != [(q, s) for q, s in parent.items() if q in reps]:
        raise ValueError("representatives differ from full catalog")
    with (dest / "map.tsv").open() as stream:
        for q, row in zip(parent, csv.DictReader(stream, delimiter="\t"), strict=True):
            r = row["representative"]
            if q != row["transcript"] or r not in reps or (q == r) != (q in reps):
                raise ValueError("inconsistent representative map")
    word = "CAACGCAGAGTACGGG"
    suffix = low_expression_stages.reverse(word)
    return {name: sum(word in s[:24] or suffix in s[-24:] for s in records.values())
            for name, records in (("full", parent), ("rep", reps))}


ARMS = ("disabled", "candidate")
OUTPUTS = ("full.fa", "rep.fa", "graph.gfa", "map.tsv", "confidence.tsv", "filtered.fa")


def fingerprint(dest):
    report = dict(csv.reader((dest / "report.tsv").read_text().splitlines(), delimiter="\t"))
    stable = {k: v for k, v in report.items() if not k.endswith("_ms")}
    content = {name: sha(dest / name) for name in OUTPUTS}
    return hashlib.sha256(json.dumps([stable, content], sort_keys=True).encode()).hexdigest()


def measure(work, root):
    """One warm-up and a reversed pair of comparisons in each library."""
    for index, (row, files, _, _) in enumerate(libraries(root)):
        run = row["run"]
        folder = work / run
        pristine = fingerprint(folder)
        signatures, timing = {}, []
        for trial in range(3):
            order = ARMS if (index + trial) % 2 == 0 else ARMS[::-1]
            for arm in order:
                dest = folder / f"{arm}{trial}"
                usage = assemble(work / arm, dest, files, row)
                signature = fingerprint(dest)
                if signatures.setdefault(arm, signature) != signature:
                    raise ValueError(f"{run} {arm} changed on repeat")
                if arm == "disabled" and signature != pristine:
                    raise ValueError(f"{run} disabled output differs from pristine")
                timing.append(dict(trial=trial, arm=arm, **usage))
                print(run, trial, arm, usage, flush=True)
        metrics = dict(pristine=pristine, **signatures, timing=timing)
        (folder / "timing.json").write_text(json.dumps(metrics))


def changes(run, catalog, groups, results):
    (_, before, base_edges), (_, after, new_edges) = results
    for name, cohort in groups.items():
        yield dict(run=run, catalog=catalog, group=name, eligible=len(cohort),
                   control=len(before & cohort), candidate=len(after & cohort),
                   gained=len((after - before) & cohort), lost=len((before - after) & cohort),
                   edges=len(base_edges & cohort), new_edges=len(new_edges & cohort),
                   edge_gains=len((new_edges - base_edges) & cohort),
                   edge_losses=len((base_edges - new_edges) & cohort))


def write_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def replay(work, root, mm):
    """Recreate the primary catalogs once, without replacing the original timings."""
    for row, files, _, _ in libraries(root):
        folder = work / row["run"]
        folder.mkdir()
        for arm in ARMS:
            dest = folder / f"{arm}0"
            assemble(work / arm, dest, files, row)
            for catalog in ("full", "rep"):
                align(mm, files["reference"], dest / (catalog + ".fa"))
            print(row["run"], arm, "assembled and aligned", flush=True)


def rescue(dest):
    """Append unique short depth rejects using only the two assembler FASTAs."""
    def canonical(seq):
        return min(seq, low_expression_stages.reverse(seq))

    full, output = dest / "full.fa", dest / "rescue.fa"
    seen, names = set(), set()
    for name, _, seq in ev.read_fasta(full):
        names.add(name)
        if 300 <= len(seq) < 500:
            seen.add(canonical(seq))
    shutil.copyfile(full, output)
    with output.open("a") as out:
        index = 0
        for name, _, seq in ev.read_fasta(dest / "filtered.fa"):
            if not name.startswith("filtered_depth_") or not 300 <= len(seq) < 500:
                continue
            key = canonical(seq)
            if key in seen:
                continue
            seen.add(key)
            index += 1
            while f"rescue_{index}" in names:
                index += 1
            out.write(f">rescue_{index}\n{seq}\n")


def check_catalog(fasta, paf, expected):
    if sha(fasta) != expected["fasta_sha256"] or sha(paf) != expected["paf_sha256"]:
        raise ValueError(f"primary FASTA or PAF changed for {fasta}")


def followup(work, root, mm):
    def recorded(suffix):
        with MANIFEST.with_name(f"v3_short_study{suffix}.tsv").open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    primary = {(r["run"], r["arm"], r["catalog"]): r for r in recorded("")}
    signatures = {(r["run"], r["arm"]): r["output_sha256"]
                  for r in recorded("_timings") if r["trial"] == "0"}
    strata, extra = [], []
    for row, files, genes, groups in libraries(root):
        run = row["run"]
        for arm in ARMS:
            dest = work / run / f"{arm}0"
            if fingerprint(dest) != signatures[run, arm]:
                raise ValueError(f"{run} {arm} changed assembly or filtered FASTA")
            for catalog in ("full", "rep"):
                fasta = dest / (catalog + ".fa")
                paf = fasta.with_suffix(".paf")
                expected = primary[run, arm, catalog]
                check_catalog(fasta, paf, expected)
                stats, matched, edges = score(fasta, paf, genes, groups, separate=True)
                strata.extend(dict(run=run, catalog=catalog, arm=arm, **s)
                              for s in stats.pop("cohorts"))
                if any(str(v) != expected[k] for k, v in dict(bi90=len(matched), **stats).items()):
                    raise ValueError(f"{run} {arm} {catalog} changed score")
                if (arm, catalog) == ("candidate", "full"):
                    base_edges, base_records = edges, stats["records"]
        print(run, "verified both arms and catalogs", flush=True)

        dest = work / run / "candidate0"
        usage = timed([sys.executable, "-BS", __file__, "rescue", dest], dest / "append.log")
        fasta = dest / "rescue.fa"
        paf = align(mm, files["reference"], fasta)
        if not paf.read_bytes().startswith((dest / "full.paf").read_bytes()):
            raise ValueError(f"{run} original query alignments changed")
        stats, matched, edges = score(fasta, paf, genes, groups, separate=True)
        strata.extend(dict(run=run, catalog="full", arm="rescue", **s)
                      for s in stats.pop("cohorts"))
        extra.append(dict(run=run, eligible=len(groups["all"]), bi90=len(matched), **stats,
                          added=stats["records"] - base_records,
                          new_short_ids=",".join(sorted((edges - base_edges) & groups["short"])),
                          **usage, fasta_sha256=sha(fasta), paf_sha256=sha(paf)))
    write_table(work / "v3_short_study_separate.tsv", strata)
    write_table(work / "v3_short_study_rescue.tsv", extra)


def report(work, root, mm):
    summary, strata, diagnostic, timings = [], [], [], []
    for row, files, genes, groups in libraries(root):
        run = row["run"]
        folder = work / run
        evidence = json.loads((folder / "timing.json").read_text())
        if fingerprint(folder) != evidence["pristine"]:
            raise ValueError("changed diagnostic catalog")
        diagnostic.extend(dict(run=run, **d) for d in diagnose(folder, groups))
        for usage in evidence["timing"]:
            arm = usage["arm"]
            dest = folder / f"{arm}{usage['trial']}"
            if fingerprint(dest) != evidence[arm] or evidence["disabled"] != evidence["pristine"]:
                raise ValueError("changed assembly")
            timings.append(dict(run=run, **usage, output_sha256=evidence[arm]))
        tags = {arm: catalog_check(folder / f"{arm}0") for arm in ARMS}
        for catalog in ("full", "rep"):
            results = []
            for arm in ARMS:
                dest = folder / f"{arm}0"
                fasta = dest / (catalog + ".fa")
                paf = align(mm, files["reference"], fasta)
                if arm == "disabled" and catalog == "full" and sha(paf) != sha(folder / "full.paf"):
                    raise ValueError("disabled alignment differs from pristine")
                stats, matched, edges = score(fasta, paf, genes, groups)
                results.append((stats, matched, edges))
                summary.append(dict(run=run, catalog=catalog, arm=arm, eligible=len(groups["all"]),
                                    bi90=len(matched), **stats, tag_ends=tags[arm][catalog],
                                    fasta_sha256=sha(fasta), paf_sha256=sha(paf)))
                print(run, catalog, arm, len(matched), stats["f1_pct"], flush=True)
            strata.extend(changes(run, catalog, groups, results))
    for suffix, rows in (("", summary), ("_strata", strata), ("_diagnosis", diagnostic),
                         ("_timings", timings)):
        write_table(work / f"v3_short_study{suffix}.tsv", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("probe", "measure", "report", "replay", "followup", "rescue"))
    parser.add_argument("work", type=Path, help="private directory (candidate output directory for rescue)")
    parser.add_argument("inputs", type=Path, nargs="?", help="read-only input root, omitted for rescue")
    args = parser.parse_args()
    if args.stage == "rescue":
        rescue(args.work)
        return
    if args.inputs is None:
        parser.error("this stage requires the recovery inputs")
    root, work = args.inputs.resolve(), args.work.resolve()
    mm = root / "next-20261222/minimap2-2.31/minimap2"
    if subprocess.check_output([mm, "--version"], text=True).strip() != "2.31-r1302":
        raise ValueError("unexpected minimap2 version")
    if args.stage == "probe":
        for row, files, _, _ in libraries(root):
            folder = work / row["run"]
            assemble(work / "control", folder, files, row)
            probe(mm, files["reference"], folder)
    elif args.stage == "measure":
        measure(work, root)
    elif args.stage == "replay":
        replay(work, root, mm)
    elif args.stage == "followup":
        followup(work, root, mm)
    else:
        report(work, root, mm)


if __name__ == "__main__":
    main()
