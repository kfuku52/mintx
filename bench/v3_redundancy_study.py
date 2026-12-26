"""Offline four-library experiment. See docs/v3_redundancy_study.md for replay."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import time

import phase1_plan as plan
import phase1_worker as worker
from phase1_plan import ROOT, digest, encode, require, sha
from phase1_representatives import subset
from phase1_worker import ev, oto
from transcript_output import collect_hits, lengths_of

STEM = "v3_redundancy_study"
# The recorded run predates the public history rewrite.
MEASURED_SNAPSHOT = "8caa3acb645383693e9000ba5ee1f82608b8a643"
MEASURED_DRIVER = "136abfc2beb655b866ebf9d28764e1b5dd69344e63c7a44ed30bcf60a969be7a"
MEASURED_EVALUATORS = "3c92394ecd48cc597c868bb7beb8ffec23011abfe28532a3438b5d25c0d74672"
REPLAY_SNAPSHOT = "02bded409c88d8f3ef0ac430b7b2621d8487b31f"
REPLAY_EVALUATORS = "d7c73efe0c6c6075c11fececbf1072d84b75aea003ccb588b95b73226e4c809a"
BASE = "bee01994ae69c4c38812755e21c210615943ef9616911968d3d6713a71ca5fb3"
CANDIDATE = "be9da16404ba76cb5d41e92be336cb49c2eb3ebf7a102ce83ec73ac8c20d4ec7"
HOOK = "crates/mintx-v3/src/redundancy.rs"
MODULE = "crates/mintx-v3/src/redundancy/study.rs"
INPUTS = ROOT/"docs/evidence/recovery_inputs.tsv"
INPUT_SHA = "15d67789c37c9bbca0e788ff31665cae95b884b940d9d5593856b69e4c6f8a51"
EVIDENCE = INPUTS.with_name(STEM+".json")
FLY = "SRR27930027"
BUILDS = ("base", "candidate")
CATALOGS = ("full", "rep")
OPTIONS = ("assemble", "--threads", "2", "--organism", "eukaryote")
OUTPUTS = {"-o": "full.fa", "--representatives": "rep.fa", "--representative-map": "map.tsv",
           "--component-confidence": "confidence.tsv", "--filtered": "filtered.fa", "--report": "report.tsv"}


def inputs(root, run, plant_genome):
    if run == FLY:
        d = root/"dec19-isoforms/fly150"
        ref = root/"dec19-isoforms/flyref"
        return dict(r1=d/"reads_1.fq.gz", r2=d/"reads_2.fq.gz", salmon=d/"salmon/quant.sf",
                    reference=ref/"Drosophila_melanogaster.BDGP6.54.cdna.all.fa",
                    genome=ref/"Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa")
    d = root/"graph-ablation-20261225/inputs"/run
    return dict(r1=d/"r1.fq", r2=d/"r2.fq", reference=d/"templates.fa", genome=plant_genome,
                salmon=root/"shirokane-v3-busco-20261220/input"/run/"quant.sf")


def manifest():
    require(sha(INPUTS) == INPUT_SHA, "input manifest changed")
    with INPUTS.open() as stream:
        return {r["run"]: r for r in csv.DictReader(stream, delimiter="\t")}


def validate(files, row):
    for key, path in files.items():
        require(sha(path) == row[key], f"{row['run']} changed {key}")
    ids = ev.read_expressed_transcripts(files["salmon"])
    require(len(ids) == int(row["eligible"]) and
            digest(json.dumps(sorted(ids)).encode()) == row["eligible_sha256"], "eligible IDs")
    return ids


def assemble(binary, files, pairs, out, extra=()):
    out.mkdir()
    argv = [binary, *OPTIONS, *extra, "--scratch-dir", out, "-1", files["r1"], "-2", files["r2"]]
    for key, name in OUTPUTS.items():
        argv.extend([key, out/name])
    start = time.monotonic()
    pid = os.posix_spawn(binary, list(map(str, argv)), os.environ)
    _, status, usage = os.wait4(pid, 0)
    seconds = time.monotonic() - start
    require(os.waitstatus_to_exitcode(status) == 0, f"assembly failed {out}")
    with (out/"report.tsv").open() as stream:
        report = dict(csv.reader(stream, delimiter="\t"))
    times = {k: int(report.pop(k)) for k in list(report) if k.endswith("_ms")}
    hashes = {name: sha(out/name) for name in OUTPUTS.values() if name != "report.tsv"}
    count = subset(out/"full.fa", out/"rep.fa", out/"map.tsv", hashes["full.fa"],
                   int(report["output_records"]))
    require(report["engine"] == "v3" and report["threads"] == "2" and report["organism"] == "eukaryote"
            and int(report["input_records"]) == 2*pairs and count == int(report["representative_records"]),
            "unexpected assembly report")
    hashes["non_time_report"] = digest(encode(report))
    result = dict(wall_s=round(seconds, 5), cpu_s=round(usage.ru_utime + usage.ru_stime, 5),
                  rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024), **times)
    return result, hashes, report


def hook(source):
    old = """if eukaryote && n != long.sequence.len() {
            return None;
        }"""
    new = """if eukaryote && n != long.sequence.len() {
            return (n >= 500
                && long.sequence.len() - n <= (n / 20).min(2 * self.graph.k)
                && differences.next().is_none()
                && self.weak_subwalk(short, long, reverse, start))
            .then_some(Reason::WeakVariant);
        }"""
    require(source.count(old) == 1 and source.count("#[derive(Clone, Copy)]") == 1,
            "unexpected redundancy hook")
    return source.replace(old, new).replace(
        "#[derive(Clone, Copy)]", '#[path = "redundancy/study.rs"]\nmod study;\n\n#[derive(Clone, Copy)]', 1)


def sources():
    files = plan.source_files()
    files.pop(MODULE)
    require(plan.source_hash(files) == BASE, "expected supplied baseline")
    return files


def stage(work):
    files = sources()
    tree = work/"candidate"
    tree.mkdir()
    for name in [*files, MODULE]:
        dest = tree/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT/name, dest)
    path = tree/HOOK
    path.write_text(hook(path.read_text()))
    return verify_tree(tree)


def verify_tree(tree):
    files = sources()
    files[MODULE] = sha(ROOT/MODULE)
    files[HOOK] = digest(hook((ROOT/HOOK).read_text()).encode())
    require(files == {str(p.relative_to(tree)): sha(p) for p in tree.rglob("*") if p.is_file()},
            "candidate tree differs from expected overlay")
    candidate = plan.source_hash(files)
    require(candidate == CANDIDATE, "expected frozen candidate")
    return candidate


def evaluator_hashes():
    hashes = {name: sha(ROOT/"bench"/(name+".py")) for name in (
        "phase1_worker", "one_to_one_recovery", "transcript_output",
        "evaluate_real_rnaseq_assemblies", "phase1_representatives", "phase1_plan")}
    require(plan.source_hash(hashes) == REPLAY_EVALUATORS, "expected frozen public evaluators")
    return hashes


def replay_provenance():
    """Check both sets of pins and label new measurements with the public files."""
    recorded = json.loads(EVIDENCE.read_bytes())
    actual = dict(snapshot=REPLAY_SNAPSHOT, driver_sha256=sha(Path(__file__)),
                  evaluator_sha256=evaluator_hashes())
    measured = recorded["evaluator_sha256"]
    require(recorded["snapshot"] == MEASURED_SNAPSHOT and recorded["driver_sha256"] == MEASURED_DRIVER
            and measured.keys() == actual["evaluator_sha256"].keys()
            and plan.source_hash(measured) == MEASURED_EVALUATORS, "changed measurement provenance")
    require(recorded["public_replay"] == actual, "changed public replay provenance")
    return actual


def build_info(work):
    trees = {"base": ROOT, "candidate": work/"candidate"}
    binaries = {b: work/(b+"-target/release/mintx") for b in BUILDS}
    candidate = verify_tree(trees["candidate"])
    for label, tree in trees.items():
        binary = binaries[label]
        subprocess.run(["cargo", "build", "--locked", "--release"], cwd=tree, check=True,
                       env=dict(os.environ, CARGO_TARGET_DIR=str(binary.parents[1])))
        require(subprocess.check_output([binary, "--version"]).strip() == b"mintx 0.7.0", "build version")
    hashes = {b: sha(path) for b, path in binaries.items()}
    require(len(set(hashes.values())) == 2 and candidate == verify_tree(trees["candidate"]), "stale build")
    return binaries, dict(source_sha256=dict(base=BASE, candidate=candidate),
                          module_sha256=sha(ROOT/MODULE), hook_sha256=sha(trees["candidate"]/HOOK),
                          cargo_lock_sha256=sha(ROOT/"Cargo.lock"), binary_sha256=hashes,
                          rustc=subprocess.check_output(["rustc", "-Vv"], text=True).strip(),
                          cargo=subprocess.check_output(["cargo", "-V"], text=True).strip(),
                          platform=platform.platform(), python=platform.python_version(),
                          options=OPTIONS, outputs=OUTPUTS, input_manifest_sha256=INPUT_SHA)


def check_outputs(expected, actual):
    require(actual == expected, f"deterministic outputs changed: "
            f"{[k for k in expected if actual.get(k) != expected[k]]}")


def summarize(pairs):
    """Summarize only the timed pairs, separately for each library."""
    means = {b: {k: statistics.mean(pair[b][k] for pair in pairs)
                 for k in ("wall_s", "cpu_s", "inference_ms", "build_ms")} for b in BUILDS}
    return dict(means=means, peak_bytes={b: max(p[b]["rss_bytes"] for p in pairs) for b in BUILDS},
                wall_change_pct=100*(means["candidate"]["wall_s"]/means["base"]["wall_s"]-1),
                wall_pair_changes_pct=[100*(p["candidate"]["wall_s"]/p["base"]["wall_s"]-1) for p in pairs])


def measure(work, root, plant_genome):
    provenance = replay_provenance()
    binaries, meta = build_info(work)
    meta.update(provenance)
    meta["runs"] = {}
    for i, (run, row) in enumerate(manifest().items()):
        files = inputs(root, run, plant_genome)
        validate(files, row)
        pairs = int(row["pairs"])
        dest = work/run
        dest.mkdir()
        data = dict(pairs=pairs, eligible=int(row["eligible"]), eligible_sha256=row["eligible_sha256"],
                    input_sha256={k: row[k] for k in files}, outputs={}, order=[], times=[],
                    reports={})
        for trial in range(3):  # Warm up each binary, then two opposite-order pairs.
            order = BUILDS if (i + trial) % 2 == 0 else BUILDS[::-1]
            data["order"].append(order)
            times = {}
            for b in order:
                out = dest/(b if trial == 0 else f"{b}-{trial}")
                timing, hashes, report = assemble(binaries[b], files, pairs, out)
                if trial == 0:
                    data["outputs"][b] = hashes
                    data["reports"][b] = {k: report[k] for k in (
                        "k", "fragment_storage", "output_records", "output_bases", "representative_records",
                        "filtered_contained_records", "filtered_weak_variant_records", "filtered_incomplete_records")}
                else:
                    check_outputs(data["outputs"][b], hashes)
                    shutil.rmtree(out)
                times[b] = timing
                print(run, trial, b, timing["wall_s"], report["output_records"], flush=True)
            data["times"].append(times)
        data["timing_summary"] = summarize(data["times"][1:])
        if i == 0:
            # This mode must bypass the entire redundancy step.
            control = {}
            for b in BUILDS:
                _, control[b], report = assemble(binaries[b], files, pairs, dest/(b+"-keep"),
                                                  ("--keep-short-fragments",))
                require(report["keep_short_fragments"] == "true", "control mode")
            check_outputs(control["base"], control["candidate"])
            data["keep_short_fragments"] = control
        validate(files, row)
        meta["runs"][run] = data
        (dest/"measurement.json").write_bytes(encode(data))
    require(meta["binary_sha256"] == {b: sha(path) for b, path in binaries.items()} and
            meta["source_sha256"]["candidate"] == verify_tree(work/"candidate") and
            provenance == replay_provenance(), "changed during timing")
    (work/"measurements.json").write_bytes(encode(meta))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "measure", "score"))
    parser.add_argument("work", type=Path)
    parser.add_argument("--inputs", type=Path, help="local input root for measure and score")
    parser.add_argument("--plant-genome", type=Path, help="manifest-matched TAIR10 .fa.gz")
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(not work.is_relative_to(ROOT) and not work.stat().st_mode & 0o077, "private external scratch only")
    if args.action == "stage":
        print(stage(work))
    elif args.inputs is None or args.plant_genome is None:
        parser.error("measure and score require --inputs and --plant-genome")
    elif args.action == "measure":
        measure(work, args.inputs, args.plant_genome)
    else:
        score(work, args.inputs, args.plant_genome)


def align(mm, ref, query, path, options=ev.REFERENCE_ALIGNMENT_OPTIONS):
    with path.open("wb") as out:
        subprocess.run([mm, *options, "-t", "2", ref, query], stdout=out, check=True)
    return sha(path)


def related_ids(paf, ids, genes):
    """Eligible cross-gene cDNA pairs passing the same bilateral 90 test."""
    related = set()
    for h in ev.parse_paf(paf):
        q, t = h["query"], h["target"]
        if (q in ids and t in ids and genes[q] != genes[t] and h["identity"] >= .95 and h["block"] >= 100
                and 10*(h["qend"]-h["qstart"]) >= 9*h["qlen"]
                and 10*(h["tend"]-h["tstart"]) >= 9*h["tlen"]):
            related.update([q, t])
    return related


def strata(files, ids, lengths, genes, self_paf):
    with files["salmon"].open() as stream:
        low = {r["Name"] for r in csv.DictReader(stream, delimiter="\t") if 1 <= float(r["TPM"]) < 5}
    sizes = Counter(genes[t] for t in ids)
    return dict(short={t for t in ids if lengths[t] < 500}, low=low,
                isoform={t for t in ids if sizes[genes[t]] > 1},
                related=related_ids(self_paf, ids, genes))


def gene_matches(graph, genes):
    # As in selection_recovery.md, exclude queries ambiguous between genes.
    grouped = defaultdict(dict)
    for q, ts in graph.items():
        names = {genes[t] for t in ts}
        if len(names) == 1:
            grouped[names.pop()][q] = ts
    return Counter({gene: oto.matching_size(edges) for gene, edges in grouped.items()})


def quality(mm, files, fa, ids, genes, groups):
    lengths = lengths_of(fa)
    n = len(lengths)
    row = dict(records=n, bases=sum(lengths.values()), short=sum(v < 300 for v in lengths.values()),
               targets=len(ids), chimera=None, genome_paf_sha256=None)
    paf = fa.with_suffix(".rna.paf")
    row["rna_paf_sha256"] = align(mm, files["reference"], fa, paf)
    hits = collect_hits(lengths, paf, genes.keys(), ids)
    row["partial"] = len(hits.partial)
    genome = fa.with_suffix(".genome.paf")
    row["genome_paf_sha256"] = align(mm, files["genome"], fa, genome, ev.GENOME_ALIGNMENT_OPTIONS)
    stats = worker.euk_metrics(paf, genome, ids, n)
    require(row["partial"] == stats["partial"], "different partial definitions")
    row["chimera"] = int(stats["chimera_candidate_sequences"])

    targets = {}
    for name, graph in [("bi90", hits.graph), ("bi95", hits.stringent)]:
        targets[name] = {t for ts in graph.values() for t in ts}
        count = stats[name]["one_to_one"]
        require(count == oto.matching_size(graph) and len(targets[name]) == stats[name]["targets"]
                and len(graph) == stats[name]["queries"], "different matching definitions")
        row[name] = count
        row[name+"_f1_pct"] = 200*count/(n+len(ids))
        row[name+"_ids"] = len(targets[name])
    for name, group in groups.items():
        row[name+"_targets"] = len(group)
        row[name+"_hits"] = oto.matching_size({q: ts & group for q, ts in hits.graph.items()})
    counts = gene_matches(hits.graph, genes)
    row.update(genes=len(counts), multi=sum(x >= 2 for x in counts.values()),
               extra=sum(counts.values())-len(counts), fasta_sha256=sha(fa))
    return row, targets, counts


def turnover(before, after, groups):
    change = {}
    for key in ("bi90", "bi95"):
        lost = before[key] - after[key]
        gained = after[key] - before[key]
        change[key] = dict(lost=sorted(lost), gained=sorted(gained),
                           lost_by_group={k: sorted(lost & group) for k, group in groups.items()},
                           gained_by_group={k: sorted(gained & group) for k, group in groups.items()})
    return change


def sequence_changes(dest, catalog):
    sequences = [Counter(s for _, _, s in ev.read_fasta(dest/b/(catalog+".fa"))) for b in BUILDS]
    removed, added = sequences[0]-sequences[1], sequences[1]-sequences[0]
    changed = dict(removed=removed.total(), added=added.total(),
                   removed_bases=sum(len(s)*n for s, n in removed.items()),
                   added_bases=sum(len(s)*n for s, n in added.items()))
    for side, seq in [("removed", removed), ("added", added)]:
        changed[side+"_short"] = sum(n for s, n in seq.items() if len(s) < 300)
    if catalog == "full":
        weak = [Counter(s for name, _, s in ev.read_fasta(dest/b/"filtered.fa")
                        if name.startswith("filtered_weak_variant_")) for b in BUILDS]
        changed["new_weak"] = (weak[1]-weak[0]).total()
        changed["removed_new_weak"] = (removed & (weak[1]-weak[0])).total()
    return changed


def score(work, root, plant_genome):
    mm = root/"next-20261222/minimap2-2.31/minimap2"
    meta = json.loads((work/"measurements.json").read_bytes())
    require(meta["source_sha256"] == dict(base=BASE, candidate=verify_tree(work/"candidate")), "sources")
    for key, value in replay_provenance().items():
        require(meta[key] == value, f"{key} changed since measurement")
    meta.update(minimap2_sha256=sha(mm),
                minimap2=subprocess.check_output([mm, "--version"], text=True).strip(),
                reference_options=ev.REFERENCE_ALIGNMENT_OPTIONS, genome_options=ev.GENOME_ALIGNMENT_OPTIONS)
    require(meta["minimap2"] == "2.31-r1302", "minimap2 release")
    rows, refs = [], {}
    for run, row in manifest().items():
        dest, data = work/run, meta["runs"][run]
        files = inputs(root, run, plant_genome)
        ids = validate(files, row)
        require(data["input_sha256"] == {k: row[k] for k in files}, "different inputs")
        lengths, genes = ev.read_reference_transcripts(files["reference"])
        require(ids <= genes.keys(), "missing eligible RNA")
        ref = row["reference"]
        if ref not in refs:
            path = work/(ref+".paf")
            refs[ref] = path, align(mm, files["reference"], files["reference"], path)
        self_paf, data["self_paf_sha256"] = refs[ref]
        groups = strata(files, ids, lengths, genes, self_paf)
        data["changes"] = {}
        for kind in CATALOGS:
            results, counts = {}, {}
            for b in BUILDS:
                fa = dest/b/(kind+".fa")
                require(all(sha(dest/b/k) == data["outputs"][b][k] for k in OUTPUTS.values()
                            if k != "report.tsv"), "changed output")
                q, results[b], counts[b] = quality(mm, files, fa, ids, genes, groups)
                report = data["reports"][b]
                expected = "output_records" if kind == "full" else "representative_records"
                require(q["records"] == int(report[expected]) and
                        (kind != "full" or q["bases"] == int(report["output_bases"])), "catalog size")
                rows.append(dict(run=run, build=b, catalog=kind, **q))
                print(run, b, kind, q["records"], q["bi90"], q["bi95"], flush=True)
            before, after = (counts[b] for b in BUILDS)
            data["changes"][kind] = dict(**turnover(*results.values(), groups),
                                         gene_decreases=dict(before-after), gene_increases=dict(after-before),
                                         **sequence_changes(dest, kind))
        validate(files, row)
    require(sha(mm) == meta["minimap2_sha256"], "minimap2 changed")
    table = work/(STEM+".tsv")
    with table.open("w") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    meta["tsv_sha256"] = sha(table)
    table.with_suffix(".json").write_bytes(encode(meta))


if __name__ == "__main__":
    main()
