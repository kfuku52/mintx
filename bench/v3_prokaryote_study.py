"""Matched short-read bacterial study. See docs/v3_prokaryote_study.md."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import time

import phase1_panel as panel
import phase1_worker as worker
import v3_output_study as replay
import v3_redundancy as paired
from phase1_panel import campaign, p, plan, r, require, sha

RUNS = panel.BACTERIA
BASE = replay.MEASURED_COMMIT
PRIOR = p.EVIDENCE/"v3_redundancy.json"
MEASURED_PRIOR = "10ebeba9e7b8a4558314e6235da8f15ebfb783b38d740c529f9b0c3c922442fb"
PUBLIC_PRIOR = "8fee4392778457a91ccb778aa58aaf495db64845c72d6f154d8bfb0a616066d2"
THREADS = 3


def frozen():
    bacteria = p.EVIDENCE/"phase1_bacteria.json"
    require(sha(PRIOR) == PUBLIC_PRIOR and
            sha(bacteria) == "bfd5ce0abf6d2b74ef12a7ed0babd666bbb998ff84a82b62151df52060df6763",
            "changed published inputs")
    prior = r.read(PRIOR)
    require(r.read(bacteria)["lock_sha256"] == replay.MEASURED_LOCK
            and sha(plan.LOCK) == p.LOCK_SHA == prior["lock_sha256"] == replay.PUBLIC_LOCK
            and sha(Path(worker.__file__)) == prior["worker_sha256"], "Phase 1 inputs changed")
    for name in [plan.REFERENCES, *plan.MODULES]:
        require(sha(plan.ROOT/name) == p.FROZEN["hashes"][name], name)


def prepare(work, run):
    """Read only this pair of receipts. Use the published digests in lieu of a panel-wide snapshot."""
    require(run in RUNS, "outside bacterial panel")
    frozen()
    dest = work/run
    dest.mkdir(exist_ok=True)
    refs = work/"pkg"/plan.REFERENCES
    refs.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(plan.ROOT/plan.REFERENCES, refs)
    expected = r.read(PRIOR)["inputs"][run]
    receipts = {}
    for stage, unit in (("qc-"+run, "qc-"+run), (run+"-mintx-v3", p.unit_for(run, "mintx-v3"))):
        call = (f"print(json.dumps(confirmed(Path.home()/'benchmark_work'/{campaign.RUN!r}/{stage!r}, "
                f"{campaign.RUN!r}, {campaign.PACKAGE!r}, {unit!r})))")
        receipts[unit] = json.loads(p.remote("benchmark-compute", p.store.confirmed, call, [p.store.validate]))
    require(campaign.digest(receipts["qc-"+run]) == expected["qc_receipt_sha256"], "QC receipt")
    path = p.EVIDENCE/"phase1_bacteria.tsv"
    info = r.read(path.with_suffix(".json"))
    require(sha(path) == info["tsv_sha256"], "changed parent table")
    with path.open() as f:
        parent, = [x for x in csv.DictReader(f, delimiter="\t") if x["tool"] == "mintx-v3" and x["run"] == run]
    require(campaign.digest(receipts[p.unit_for(run, "mintx-v3")]) == parent["receipt_sha256"], "parent receipt")
    info["qc"] = {run: info["inputs"][run]["qc"]}
    qc, header = r.eligible_targets(receipts, run, info, dest)
    report, cmd = r.verify_parent(receipts, parent, info, dest, qc=qc)
    hashes = r.references(work, run)
    require(cmd == expected["command_sha256"] and hashes == expected["references"], "inputs changed")
    print(run, "verified receipts and references", flush=True)
    r.sampled_mates(work, worker, run, report)
    data = dict(qc=report["qc"], expression=header["expression"], refs=hashes, commands=cmd,
                receipt=expected["qc_receipt_sha256"])
    (dest/"input.json").write_bytes(plan.encode(data))
    paired.validate(dest, run)
    for i in (1, 2):
        (dest/f"{run}_{i}.fastq.gz").unlink()
        (dest/"reads"/f"{plan.SMALL}_{i}.fq").unlink()
    print(run, "verified nested reads", flush=True)


BUILDS = ("base", "candidate")
OUTPUTS = (*paired.OUTPUTS, "filtered.fa", "graph.gfa")
OPTIONS = r.OPTIONS.copy()
OPTIONS[OPTIONS.index("--threads")+1] = str(THREADS)
OPTIONS = r.organism_args(OPTIONS, RUNS[0]) + ["--genetic-code", "11"]


def inputs(work, run):
    frozen()
    dest = work/run
    data = r.read(dest/"input.json")
    expected = r.read(PRIOR)["inputs"][run]
    require(data["refs"] == expected["references"] and data["commands"] == expected["command_sha256"]
            and data["receipt"] == expected["qc_receipt_sha256"]
            and data["qc"]["samples"][str(plan.TARGET)]["sha256"] == expected["mates_sha256"]
            and data["expression"]["eligible_sha256"] == expected["eligible_sha256"], "panel mismatch")
    return paired.validate(dest, run)


def stats(out):
    with (out/"report.tsv").open() as f:
        report = dict(csv.reader(f, delimiter="\t"))
    require(report["threads"] == str(THREADS) and report["input_records"] == str(2*plan.TARGET)
            and report["organism"] == "prokaryote" and report["genetic_code"] == "11"
            and report["high_depth_mode"] == report["fragment_storage_mode"] == "auto"
            and report["keep_short_fragments"] == "false", "wrong assembly parameters")
    return report


def repeat_check(first, repeat):
    paired.compare(repeat, first)
    require(first["stats"] == repeat["stats"] and
            all(first["outputs"][k] == repeat["outputs"][k] for k in OUTPUTS if k != "report.tsv"),
            "changed diagnostic or non-time report")


def assemble(work, run, build, repeat=False):
    binary = work/(build+"-mintx")
    dest = work/run
    out = dest/(build+("-repeat" if repeat else ""))
    mates = inputs(work, run)
    digest = sha(binary)
    require(digest == r.read(work/"build.json")[build], "changed build")
    require(subprocess.check_output([binary, "--version"]).strip() == b"mintx 0.7.0", "wrong version")
    out.mkdir()
    full, rep, mapping, confidence, report, filtered, graph = (out/k for k in OUTPUTS)
    args = [binary, *OPTIONS, "--scratch-dir", out, "-1", mates[0], "-2", mates[1], "-o", full,
            "--report", report, "--component-confidence", confidence, "--representatives", rep,
            "--representative-map", mapping, "--filtered", filtered, "--gfa", graph]
    load = os.getloadavg()[0]
    start = time.monotonic()
    pid = os.posix_spawn(binary, list(map(str, args)), os.environ)
    _, status, usage = os.wait4(pid, 0)
    seconds = round(time.monotonic()-start, 4)
    end_load = os.getloadavg()[0]
    require(os.waitstatus_to_exitcode(status) == 0 and sha(binary) == digest, "failed assembly or changed build")
    values = stats(out)
    outputs = {k: sha(out/k) for k in OUTPUTS}
    n = r.subset(full, rep, mapping, outputs["full.fa"], int(values["output_records"]))
    require(n == int(values["representative_records"]), "representative count")
    measurement = dict(seconds=seconds, cpu_seconds=round(usage.ru_utime+usage.ru_stime, 4),
                       load1=[round(load, 2), round(end_load, 2)],
                       rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
                       input_sha256=sha(dest/"input.json"), binary_sha256=digest, outputs=outputs,
                       stats={k: v for k, v in values.items() if not k.endswith("_ms")},
                       timing_ms=paired.stages(out, dict(outputs=outputs)))
    if repeat:
        repeat_check(r.read(dest/build/"measurement.json"), measurement)
    (out/"measurement.json").write_bytes(plan.encode(measurement))
    print(run, out.name, seconds, measurement["cpu_seconds"], values["output_records"], n, flush=True)
    if repeat:
        for k in OUTPUTS:
            if k != "report.tsv":
                (out/k).unlink()


def lineage(work):
    path = work/f"{panel.LINEAGE}.{panel.DATE}.tar.gz"
    require(sha(path) == panel.SHA, "bacterial archive")
    with tarfile.open(path) as tf:
        ids = [Path(m.name).stem for m in tf if m.name.endswith(".hmm")]
        cfg = dict(line.split("=", 1) for line in
                   tf.extractfile(panel.LINEAGE+"/dataset.cfg").read().decode().splitlines())
        scores = tf.extractfile(panel.LINEAGE+"/scores_cutoff").read().decode().splitlines()
        require(cfg["name"] == panel.LINEAGE and cfg["creation_date"] == panel.DATE
                and cfg["OrthoDB_version"] == "12.1" and panel.LINEAGE+"/lengths_cutoff" not in tf.getnames()
                and int(cfg["number_of_BUSCOs"]) == len(ids) == len(scores) == panel.N
                and set(ids) == {x.split()[0] for x in scores}
                == set(r.read(p.EVIDENCE/"phase1_bacteria.json")["marker_ids"]), "unexpected inventory")
    subprocess.run([work/"base-mintx", "db", "ensure", "completeness", "--lineage", path,
                    "--db-dir", work/"db", "--no-auto-download-db"], check=True)
    require(sha(work/panel.INDEX) == panel.INDEX_SHA, "different Phase 1 model")
    return path, set(ids)


def native(work, db, fa, n):
    path, ids = db
    summary, markers = fa.with_suffix(".summary"), fa.with_suffix(".markers")
    cmd = p.native_command(work, path, fa, 11, summary, markers)
    cmd[cmd.index("-t")+1] = str(THREADS)
    subprocess.run([work/"base-mintx", *cmd[1:]], check=True)
    previous = p.VERSION
    calls = {}
    try:
        p.VERSION = "0.7.0"
        with summary.open() as s, markers.open() as m:
            full, = csv.DictReader(s, delimiter="\t")
            result = p.recount(full, csv.DictReader(m, delimiter="\t"), ids, 11, n, calls=calls)
    finally:
        p.VERSION = previous
    return dict(C=result["C"], D=result["D"], n=result["n"], summary_sha256=sha(summary),
                marker_sha256=sha(markers)), calls


def incidences(lengths, bed, paf, circular, eligible):
    """Count every witness, even after another record recovered that CDS. Verify union against frozen score."""
    pro = worker.pro
    hits, targets = pro.hits(paf, lengths)
    features, _ = pro.read_cds(bed, circular, targets)
    sizes = {key: sum(b-a for _, a, b in features[key]) for key in eligible}
    blocks = defaultdict(set)
    for key in eligible:
        for chrom, a, b in features[key]:
            for i in range(a // 1000, (b-1) // 1000 + 1):
                blocks[chrom, i].add(key)
    found = defaultdict(set)
    for q, alignments in hits.items():
        chains = [(h,) for h in alignments]
        chains.extend((x, y) for x, y in combinations(alignments, 2)
                      if x.chrom in circular and (x.touches(y) or y.touches(x)))
        for chain in chains:
            candidates = {key for h in chain for i in range(h.start // 1000, (h.end-1) // 1000 + 1)
                          for key in blocks[h.chrom, i]}
            for key in candidates:
                counts = [pro.contribution(h, a, b) for h in chain for c, a, b in features[key]
                          if h.chrom == c and h.start < b and h.end > a]
                if counts:
                    covered, matches, columns = map(sum, zip(*counts))
                    if covered*10 >= 9*sizes[key] and matches*100 >= 95*columns:
                        found[q].add(key)
    return found, {key for key in sizes if sizes[key] < 300}


def multiplicity(found):
    counts = Counter(k for keys in found.values() for k in keys)
    multi = [keys for keys in found.values() if len(keys) > 1]
    shared = [keys for keys in multi if any(counts[k] > 1 for k in keys)]
    essential = [keys for keys in shared if any(counts[k] == 1 for k in keys)]
    return dict(multi=len(multi), overlapping_multi=len(shared), essential_multi=len(essential),
                duplicate_cds=sum(n > 1 for n in counts.values()), incidences=counts.total())


def quality(mm, fa, dest, run):
    info = r.read(p.EVIDENCE/"phase1_bacteria.json")["inputs"][run]
    expr, circular = info["expression"], info["circular"]
    require(expr == r.read(dest/"input.json")["expression"], "expression criteria")
    paf, bed = fa.with_suffix(".paf"), dest/"cds.bed"
    worker.redirect([mm, "-x", "asm5", "-c", "--eqx", "-t", "2", dest/"genomic.fna.gz", fa], paf)
    eligible = r.read(dest/"eligible.json")
    q, trace = panel.score_cds(worker.pro, fa, bed, paf, circular, eligible, expr)
    lengths = {key: len(seq) for key, _, seq in worker.ev.read_fasta(fa)}
    found, short = incidences(lengths, bed, paf, circular, eligible)
    recovered = set().union(*found.values())
    digest = plan.digest(plan.encode(sorted(recovered)))
    require(trace["recovered_ids_sha256"] == digest and q["recovered"] == len(recovered)
            and q["short_cds_recovered"] == len(short & recovered), "incorrect witness sets")
    q.update(bases=sum(lengths.values()), n50=worker.ev.nx(list(lengths.values()), .5),
             short=sum(n < 300 for n in lengths.values()), genome_paf_sha256=sha(paf))
    panel.cds_fields(q, expr, remapped=False)
    sets = dict(recovered=sorted(recovered), small=sorted(short & recovered),
                hits={q: sorted(keys) for q, keys in found.items()})
    metrics = dict(records=q["records"], bases=q["bases"], short=q["short"],
                   targets=q["eligible"], cds=q["recovered"], short_targets=len(short),
                   short_hits=q["short_cds_recovered"], chimera=q["chimera_candidates"],
                   **multiplicity(found), genome_paf_sha256=q["genome_paf_sha256"],
                   recovered_sha256=digest, short_sha256=plan.digest(plan.encode(sets["small"])),
                   chimera_sha256=trace["chimera_ids_sha256"])
    return metrics, sets


def tools(work):
    mm = work/"minimap2-2.31/minimap2"
    require(sha(work/"mm.tar.gz") == panel.l.MM_SOURCE and
            subprocess.check_output([mm, "--version"]).strip() == r.MM.encode(), "minimap2 release")
    return dict(scorer_sha256=sha(work/"base-mintx"), minimap2_sha256=sha(mm),
                bacterial_index_sha256=sha(work/panel.INDEX))


def checked(work, run, build):
    dest = work/run
    out = dest/build
    first = r.read(out/"measurement.json")
    require(first["input_sha256"] == sha(dest/"input.json")
            and first["binary_sha256"] == sha(work/(build+"-mintx"))
            and first["outputs"] == {k: sha(out/k) for k in OUTPUTS}, "changed measurement")
    return first


def score(work, run, build, db):
    dest = work/run
    inputs(work, run)
    first = checked(work, run, build)
    out = dest/build
    binaries = tools(work)
    rows = []
    for kind, key in (("full", "output_records"), ("rep", "representative_records")):
        fa = out/(kind+".fa")
        metrics, sets = quality(work/"minimap2-2.31/minimap2", fa, dest, run)
        markers, calls = native(work, db, fa, metrics["records"])
        require(int(first["stats"][key]) == metrics["records"]
                and (kind != "full" or int(first["stats"]["output_bases"]) == metrics["bases"])
                and first["outputs"][fa.name] == sha(fa), "changed FASTA")
        details = fa.with_suffix(".sets.json")
        details.write_bytes(plan.encode(dict(**sets, calls=calls)))
        rows.append(dict(run=run, build=build, catalog=kind, **metrics, **markers, fasta_sha256=sha(fa),
                         sets_sha256=sha(details)))
        print(run, build, kind, metrics["cds"], metrics["short_hits"], markers["C"], markers["D"], flush=True)
    require(binaries == tools(work), "scoring tools changed")
    (out/"scores.json").write_bytes(plan.encode(dict(tools=binaries, rows=rows)))


SOURCE = replay.SOURCE
source_files = replay.source_files
CANDIDATE = "d165a5ef7156babb52f7e0b53ee668020ba0c954805b481c12394b101d536952"
REDUNDANCY = "crates/mintx-v3/src/redundancy.rs"
EXPERIMENT = "crates/mintx-v3/src/prokaryote.rs"
CANDIDATE_FILES = {
    EXPERIMENT: "bbc7db8e02dadb8f415033eca7b4356cff7676852c4d4adac56143a042c11d2b",
    REDUNDANCY: "ea303613e3ee5f9bf9854fb0381bff21f787cfe4c2cd37718c543dd1f9627c87",
}


def activate(text):
    """Wire the experiment into the pinned baseline. Protect existing witnesses."""
    require("mod prokaryote;" not in text, "already activated")
    edits = [
        ("use super::{", '#[path = "prokaryote.rs"]\nmod prokaryote;\n\nuse super::{'),
        ("        for query in order {", """        let mut pinned = vec![false; paths.len()];
        for query in order {"""),
        ("""index[&query.segment.index()]
                    .iter()
                    .find_map(|&hit| self.redundancy(paths, query, hit, eukaryote));""",
         """index[&query.segment.index()].iter().find_map(|&hit| {
                    let reason = self.redundancy(paths, query, hit, eukaryote)?;
                    pinned[hit.id] = true;
                    Some(reason)
                });"""),
        ("        let mut reasons = rejected.into_iter();", """        if !eukaryote {
            self.overlapping_units(paths, original, &mut rejected, &mut pinned);
        }
        let mut reasons = rejected.into_iter();"""),
    ]
    for old, new in edits:
        require(text.count(old) == 1, "unexpected redundancy pass")
        text = text.replace(old, new)
    return text


def expected_sources(base):
    before = replay.checked_base(base)
    candidate = {**before, **CANDIDATE_FILES}
    require(plan.source_hash(candidate) == CANDIDATE, "wrong candidate")
    return dict(base=before, candidate=candidate)


def stage_sources(work):
    base, candidate = work/"base", work/"candidate"
    sources = expected_sources(base)
    experiment = plan.ROOT/EXPERIMENT
    require(not experiment.is_symlink() and sha(experiment) == CANDIDATE_FILES[EXPERIMENT],
            "changed experiment")
    enabled = activate((base/REDUNDANCY).read_text()).encode()
    require(plan.digest(enabled) == CANDIDATE_FILES[REDUNDANCY], "changed activation")
    if not candidate.exists():
        shutil.copytree(base, candidate)
        (candidate/REDUNDANCY).write_bytes(enabled)
        shutil.copyfile(experiment, candidate/EXPERIMENT)
    require(source_files(candidate) == sources["candidate"], "changed candidate tree")
    return sources


def build(work):
    for label, files in stage_sources(work).items():
        root = work/label
        # Cargo can treat an older source in another checkout as fresh when
        # both trees share a target directory and a package version.
        target = work/("target-"+label)
        target.mkdir()
        subprocess.run(["cargo", "build", "--workspace", "--release", "--locked", "--offline", "-j", "2",
                        "--target-dir", target], check=True, cwd=root)
        require(source_files(root) == files, "source changed during build")
        shutil.copy2(target/"release/mintx", work/(label+"-mintx"))
    hashes = {label: sha(work/(label+"-mintx")) for label in BUILDS}
    require(hashes["base"] != hashes["candidate"], "identical binaries")
    (work/"build.json").write_bytes(plan.encode(hashes))


def turnover(before, after):
    result = {}
    for key in ("recovered", "small"):
        old, new = set(before[key]), set(after[key])
        result[key] = dict(lost=sorted(old-new), gained=sorted(new-old))
    old, new = before["calls"], after["calls"]
    require(old.keys() == new.keys(), "different marker inventories")
    result["marker_changes"] = {k: old[k]+new[k] for k in sorted(old) if old[k] != new[k]}
    return result


def graph_opportunity(paths, lengths, hits):
    """Diagnose repeated graph segments without equating a shared handle to an exact match."""
    visits = Counter(h for row in paths.values() for h in set(row))
    eligible = [q for q, row in paths.items() if lengths[q] > 600 and len(row) > 1]
    shared = [q for q in eligible if all(visits[h] > 1 for h in paths[q])]
    return dict(long_walks=len(eligible), all_segments_shared=len(shared),
                long_multi=sum(len(hits.get(q, [])) > 1 for q in eligible),
                shared_multi=sum(len(hits.get(q, [])) > 1 for q in shared))


def audit(out, counts, diagnostic=None):
    """Verify streamed rejections and associate spelled sequences, GFA walks and confidence rows."""
    filtered = Counter()
    records, bases = Counter(), Counter()
    for key, header, seq in worker.ev.read_fasta(out/"filtered.fa"):
        _, reason, length = header.split()
        reason = reason.removeprefix("reason=")
        records[reason] += 1
        bases[reason] += len(seq)
        require(key == f"filtered_{reason}_{records[reason]}" and length == f"len={len(seq)}",
                "filter header or order")
        filtered[reason, plan.digest(seq.encode())] += 1
    reasons = {key[9:-8] for key in counts if key.startswith("filtered_") and key.endswith("_records")}
    require(records.keys() <= reasons and all(int(counts[f"filtered_{k}_records"]) == records[k]
            and int(counts[f"filtered_{k}_bases"]) == bases[k] for k in reasons), "filter accounting")
    graph = hashlib.sha256()
    paths = []
    segments, lengths = {}, {}
    with (out/"graph.gfa").open("rb") as g:
        for line in g:
            if line.startswith(b"P\t"):
                _, name, path = line.split(b"\t", 2)
                paths.append((name.decode(), plan.digest(path)))
                if diagnostic is not None:
                    segments[name.decode()] = [int(h[1:-1]) for h in path.split(b"\t", 1)[0].split(b",")]
            else:
                graph.update(line)
    walks = {}
    with (out/"confidence.tsv").open() as c:
        next(c)
        for i, ((name, _, seq), (tx, path), line) in enumerate(zip(
                worker.ev.read_fasta(out/"full.fa"), paths, c, strict=True), 1):
            ident, data = line.split("\t", 1)
            require(name == tx == ident == f"tx{i}" and data.startswith(str(len(seq))+"\t"), "walk identity")
            lengths[name] = len(seq)
            walks[name] = (plan.digest(seq.encode()), path, data)
    opportunities = graph_opportunity(segments, lengths, diagnostic) if diagnostic is not None else None
    return graph.digest(), walks, filtered, opportunities


def compare_walks(dest, measurements, details):
    before = details["base", "full"]["hits"]
    g, old, filtered, opportunity = audit(dest/"base", measurements["base"]["stats"], before)
    h, new, after, _ = audit(dest/"candidate", measurements["candidate"]["stats"])
    require(g == h and not filtered-after, "changed graph or baseline rejection")
    # A sequential subsequence test also checks order, path, sequence and depth after renumbering.
    survivors = iter(new.values())
    current = next(survivors, None)
    removed = {}
    for name, value in old.items():
        if value == current:
            current = next(survivors, None)
        else:
            removed[name] = value[0]
    delta = after-filtered
    require(current is None and all(k in ("contained", "incomplete") for k, _ in delta)
            and Counter(removed.values()) == Counter(d for _, d in delta.elements()),
            "unaccounted change in survivors or filtered FASTA")
    counts = Counter(k for ids in before.values() for k in ids)
    groups = [before.get(name, []) for name in removed]
    removed_stats = dict(contained=sum(n for (k, _), n in delta.items() if k == "contained"),
                         incomplete=sum(n for (k, _), n in delta.items() if k == "incomplete"),
                         multi=sum(len(keys) >= 2 for keys in groups),
                         sole=sum(any(counts[k] == 1 for k in keys) for keys in groups))
    return removed_stats, opportunity


def reverse(seq):
    return seq.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]


def longest_prefix(query, text):
    """Search actual survivor sequences in either orientation, independently of GFA anchors."""
    best, pos = 0, 0
    while best < len(query):
        size = min(len(query), max(best+1, 600))
        pos = text.find(query[:size], pos)
        if pos < 0:
            break
        best, limit = size, len(query)+1
        while best+1 < limit:
            mid = (best+limit)//2
            if text.startswith(query[:mid], pos):
                best = mid
            else:
                limit = mid
        pos += 1
    return best


def context(query, text):
    a = longest_prefix(query, text)
    if a == len(query):
        return "whole"
    b = len(query) - longest_prefix(reverse(query), text)
    overlap = query[b:a]
    stops = (b"TAA", b"TAG", b"TGA")
    if len(overlap) >= 600 and all(any(s[i:i+3] in stops for i in range(frame, len(s)-2, 3))
                                  for s in (overlap, reverse(overlap)) for frame in range(3)):
        return "tiled"
    return "uncovered"


def changes(dest, kind):
    left, right = [Counter(seq.encode() for _, _, seq in worker.ev.read_fasta(dest/k/(kind+".fa")))
                   for k in BUILDS]
    lost, gained = left-right, right-left
    text = b"|".join(strand for seq in right for strand in (seq, reverse(seq)))
    counts = Counter()
    for seq, n in lost.items():
        counts[context(seq, text)] += n
    if kind == "full":
        require(not gained and not counts["uncovered"], "missing coding context in full output")
    return dict(removed=lost.total(), added=gained.total(),
                whole=counts["whole"], tiled=counts["tiled"], uncovered=counts["uncovered"],
                removed_short=sum(n for s, n in lost.items() if len(s) < 300),
                added_short=sum(n for s, n in gained.items() if len(s) < 300))


def catalog(out, row, run, build, kind):
    fa = out/(kind+".fa")
    require((row["run"], row["build"], row["catalog"]) == (run, build, kind), "mismatched score")
    for name, suffix in (("fasta", ".fa"), ("marker", ".markers"), ("summary", ".summary"),
                         ("genome_paf", ".paf"), ("sets", ".sets.json")):
        require(row[name+"_sha256"] == sha(fa.with_suffix(suffix)), "changed scoring artifact")
    data = r.read(fa.with_suffix(".sets.json"))
    require(row["cds"] == len(data["recovered"]) and row["short_hits"] == len(data["small"])
            and row["recovered_sha256"] == plan.digest(plan.encode(data["recovered"]))
            and row["short_sha256"] == plan.digest(plan.encode(data["small"]))
            and set(data["small"]) <= set(data["recovered"])
            and set(data["recovered"]) == set().union(*data["hits"].values())
            and all(row[k] == v for k, v in multiplicity(data["hits"]).items()), "changed CDS sets")
    return data


def trace_losses(dest, details, lost):
    """Follow each lost representative CDS through the surviving full witnesses and direct map."""
    if not lost:
        return {}
    with (dest/"candidate/map.tsv").open() as f:
        groups = {x["transcript"]: x["representative"] for x in csv.DictReader(f, delimiter="\t")}
    lengths = Counter()
    for row in (dest/"cds.bed").read_text().splitlines():
        if row and not row.startswith("#"):
            _, lo, hi, key = row.split("\t")[:4]
            lengths[key] += int(hi)-int(lo)
    result = {}
    for key in lost:
        before = [q for q, hits in details["base", "rep"]["hits"].items() if key in hits]
        after = {q: groups[q] for q, hits in details["candidate", "full"]["hits"].items() if key in hits}
        require(before and lengths[key] >= 100 and all(q != rep for q, rep in after.items()),
                "unexpected lost representative witness")
        result[key] = dict(bases=lengths[key], prior_representatives=before, surviving_full_to_rep=after)
    return result


def measurements(work, run, binaries):
    dest = work/run
    inputs(work, run)
    sample = r.read(PRIOR)["inputs"][run]
    sample.pop("builds")
    sample["input_sha256"] = sha(dest/"input.json")
    sample["builds"] = {}
    rows, details, firsts = [], {}, {}
    for build in BUILDS:
        out = dest/build
        first = firsts[build] = checked(work, run, build)
        repeat_dir = dest/(build+"-repeat")
        repeat = r.read(repeat_dir/"measurement.json")
        repeat_check(first, repeat)
        require(repeat["timing_ms"] == paired.stages(repeat_dir, repeat), "repeat report")
        scores = r.read(out/"scores.json")
        require(scores["tools"] == binaries, "scorer mismatch")
        timing = ("seconds", "cpu_seconds", "load1", "rss_bytes", "timing_ms")
        sample["builds"][build] = dict(outputs=first["outputs"], storage=first["stats"]["fragment_storage"],
                                      repeat_report_sha256=repeat["outputs"]["report.tsv"],
                                      first={k: first[k] for k in timing}, repeat={k: repeat[k] for k in timing})
        for kind, row in zip(("full", "rep"), scores["rows"], strict=True):
            details[build, kind] = catalog(out, row, run, build, kind)
            if kind == "full":
                row.update({k: first[k] for k in ("seconds", "cpu_seconds", "rss_bytes")})
                row.update({"repeat_"+k: repeat[k] for k in ("seconds", "cpu_seconds", "rss_bytes")})
            rows.append(row)
    require(firsts["base"]["input_sha256"] == firsts["candidate"]["input_sha256"], "unmatched reads")
    sample["removed"], sample["graph"] = compare_walks(dest, firsts, details)
    sample["comparisons"] = {}
    for kind in ("full", "rep"):
        result = turnover(*(details[b, kind] for b in BUILDS))
        result.update(changes(dest, kind))
        sample["comparisons"][kind] = result
    sample["representative_losses"] = trace_losses(dest, details, sample["comparisons"]["rep"]["recovered"]["lost"])
    return sample, rows


STEM = "v3_prokaryote_study"
FIELDS = """run build catalog records bases short targets cds short_targets short_hits chimera C D n
            multi overlapping_multi essential_multi duplicate_cds incidences seconds cpu_seconds rss_bytes
            repeat_seconds repeat_cpu_seconds repeat_rss_bytes recovered_sha256 short_sha256 chimera_sha256
            genome_paf_sha256 summary_sha256 marker_sha256 sets_sha256 fasta_sha256""".split()


def report(work):
    frozen()
    sources = expected_sources(work/"base")
    require(source_files(work/"candidate") == sources["candidate"], "source mismatch")
    lineage(work)
    binaries = tools(work)
    samples, rows = {}, []
    for run in RUNS:
        samples[run], results = measurements(work, run, binaries)
        rows.extend(results)
    table = work/(STEM+".tsv")
    with table.open("w") as out:
        writer = csv.DictWriter(out, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    info = dict(baseline_commit=replay.PUBLIC_COMMIT, version="0.7.0", options=OPTIONS, pairs=plan.TARGET,
                threads=THREADS, seed=plan.SEED, driver_sha256=sha(Path(__file__)),
                source_helper_sha256=sha(Path(replay.__file__)), prior_sha256=sha(PRIOR),
                cargo_lock_sha256=sources["base"]["Cargo.lock"], lock_sha256=sha(plan.LOCK),
                source_sha256={k: plan.source_hash(v) for k, v in sources.items()},
                candidate_files={k: sources["candidate"][k] for k in (EXPERIMENT, REDUNDANCY)},
                binaries_sha256={k: sha(work/(k+"-mintx")) for k in BUILDS}, tools=binaries,
                worker_sha256=sha(Path(worker.__file__)), minimap2=r.MM, minimap2_threads=2,
                minimap2_source_sha256=panel.l.MM_SOURCE, estimator=p.ESTIMATOR, lineage=p.BACTERIAL_DB._asdict(),
                genetic_code=11, orthodb_version="12.1", inputs=samples, tsv_sha256=sha(table))
    table.with_suffix(".json").write_bytes(plan.encode(info))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("sources", "build", "prepare", "assemble", "repeat", "score", "report"))
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(not work.is_relative_to(plan.ROOT) and not work.stat().st_mode & 0o077, "private external scratch")
    if args.action == "sources":
        for label, files in stage_sources(work).items():
            print(label, plan.source_hash(files))
    elif args.action == "build":
        build(work)
    elif args.action == "prepare":
        for run in RUNS:
            prepare(work, run)
    elif args.action == "assemble":
        for label in BUILDS:
            for run in RUNS:
                assemble(work, run, label)
    elif args.action == "repeat":
        for i, run in enumerate(RUNS):
            for label in (BUILDS if i % 2 else reversed(BUILDS)):
                assemble(work, run, label, repeat=True)
    elif args.action == "score":
        db = lineage(work)
        for run in RUNS:
            for label in BUILDS:
                score(work, run, label, db)
    else:
        report(work)


if __name__ == "__main__":
    main()
