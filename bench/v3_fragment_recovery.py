"""Local paired Phase 1 comparison. See docs/v3_fragment_recovery.md."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import shutil
from statistics import fmean
import subprocess

import v3_redundancy as v
from v3_redundancy import campaign, panel, p, plan, r, require, sha

BASE = "5b7ff7dbb88f2bab2b56fdfe3fba2d4949bd6dc23aad729567ab4c723f7d5678"
DEV = ("SRR9945457", "SRR32097004")
RUNS = (*p.PANEL, *p.BACTERIA)
BUILDS = ("baseline", "final")
PATHS = "crates/mintx-v3/src/paths.rs"

# Insert only in a private build of BASE. Signed, one-based segment IDs
# match the GFA. Each fragment contributes at most once per ordered link.
TRACE = """
        {
            use std::io::Write;
            let signed = |h: Handle| (h.index() as i64 + 1) * (1 - 2 * h.strand() as i64);
            let mut out = std::io::BufWriter::new(std::fs::File::create("links.tsv")?);
            for range in self.support.links.ranges(1) {
                for (a, b, n) in self.support.links.scan(range) {
                    writeln!(out, "{}\\t{}\\t{}", signed(a), signed(b), n)?;
                }
            }
            out.flush()?;
            let mut out = std::io::BufWriter::new(std::fs::File::create("tips.tsv")?);
            for i in 0..g.segments.len() {
                let id = Handle::new(i);
                for h in [id, id.rev()] {
                    writeln!(out, "{}\\t{}\\t{}\\t{}\\t{}\\t{}", signed(h), g.span(h),
                        g.support(h.rev()), self.support.fragments(h), g.unconfirmed_end(h),
                        g.segment(h).repeated_starts_only() as u8)?;
                }
            }
            out.flush()?;
        }
"""


def probe_source(source):
    site = "        self.support.links.release()?;"
    require(source.count(site) == 1, "probe site")
    return source.replace(site, TRACE + site)


def probe(work, run):
    require(run in DEV, "development only")
    dest = work/run
    out = dest/"diagnosis"
    out.mkdir(exist_ok=True)
    left, right = v.validate(dest, run)
    subprocess.run([work/"probe", *r.OPTIONS, "--scratch-dir", out, "-1", left, "-2", right,
                    "-o", "full.fa", "--gfa", "graph.gfa", "--report", "report.tsv",
                    "--component-confidence", "confidence.tsv", "--representatives", "rep.fa",
                    "--representative-map", "map.tsv"], check=True, cwd=out)
    for name in v.OUTPUTS:
        if name != "report.tsv":
            require(sha(out/name) == sha(dest/"baseline"/name), "probe changed "+name)


def fetch(work, run):
    """Read only the archived metadata, QC and pinned public inputs."""
    state = panel.cutoff(r.read(work/"state.json"))
    v.frozen(work)
    dest = work/run
    dest.mkdir(exist_ok=True)
    name = "bacteria" if run in p.BACTERIA else "completeness"
    path = p.EVIDENCE/f"phase1_{name}.tsv"
    info = r.read(path.with_suffix(".json"))
    require(sha(path) == info["tsv_sha256"], "parent table")
    if run in p.BACTERIA:
        info["qc"] = {run: info["inputs"][run]["qc"]}
    with path.open() as f:
        parent, = [x for x in csv.DictReader(f, delimiter="\t")
                   if x["tool"] == "mintx-v3" and x["run"] == run]
    receipts = state["receipts"]
    qc, header = r.eligible_targets(receipts, run, info, dest)
    report, commands = r.verify_parent(receipts, parent, info, dest, qc=qc)
    refs = r.references(work, run)
    for i, mate in enumerate(p.SAMPLES[run]["raw"], 1):
        raw = dest/f"{run}_{i}.fastq.gz"
        r.download(f"{r.PANEL}/data/{raw.name}", raw, mate["sha256"])
    source = dict(qc=report["qc"], expression=header["expression"], refs=refs, commands=commands,
                  receipt=campaign.digest(receipts["qc-"+run]))
    (dest/"input.json").write_bytes(plan.encode(source))


def sample(work, run):
    dest = work/run
    qc = r.read(dest/"input.json")["qc"]
    raw = [dest/f"{run}_{i}.fastq.gz" for i in (1, 2)]
    r.sample(v.frozen(work), raw, qc, dest/"reads")
    v.validate(dest, run)


class SaveRNA:
    """Keep a copy of the exact PAF consumed by the frozen quality function."""

    def __init__(self, worker, paf):
        self.worker = worker
        self.paf = paf

    def __getattr__(self, name):
        return getattr(self.worker, name)

    def redirect(self, args, dest):
        self.worker.redirect(args, dest)
        if dest.name == "rna.paf":
            shutil.copyfile(dest, self.paf)


def score(work, run, build):
    """Score both catalogs, preserving the RNA alignments for paired diagnosis."""
    worker = v.frozen(work)
    dest = work/run
    out = dest/build
    mm = work/"minimap2-2.31/minimap2"
    require(sha(work/"mm.tar.gz") == panel.l.MM_SOURCE and
            subprocess.check_output([mm, "--version"]).strip() == r.MM.encode(), "minimap2 release")
    binary = work/"baseline"
    tools = dict(scorer_sha256=sha(binary), minimap2_sha256=sha(mm))
    profiles = v.scorers(work, binary)
    v.validate(dest, run)
    measurement = r.read(out/"measurement.json")
    require(measurement["input_sha256"] == sha(dest/"input.json") and
            measurement["binary_sha256"] == sha(work/build) and
            measurement["outputs"] == {k: sha(out/k) for k in v.OUTPUTS}, "changed measurement")
    with (out/"report.tsv").open() as f:
        stats = dict(csv.reader(f, delimiter="\t"))
    rows = []
    for kind, key in (("full", "output_records"), ("rep", "representative_records")):
        fasta = out/(kind+".fa")
        n = int(stats[key])
        paf = out/(kind+".paf")
        metrics = v.quality(SaveRNA(worker, paf), mm, run, dest, fasta)
        if run not in p.BACTERIA:
            require(sha(paf) == metrics["rna_paf_sha256"], "RNA replay differs")
        if run == p.CILIATE:
            # Phase 1 scores this species with code 6. The eight-library
            # redundancy study did not include a ciliate.
            lineage, ids = profiles[p.EUK_DB]
            summary, markers = fasta.with_suffix(".summary"), fasta.with_suffix(".markers")
            cmd = p.native_command(work, lineage, fasta, 6, summary, markers)
            subprocess.run([binary, *cmd[1:]], check=True)
            previous = p.VERSION
            try:
                p.VERSION = "0.7.0"
                with summary.open() as s, markers.open() as m:
                    full, = csv.DictReader(s, delimiter="\t")
                    result = p.recount(full, csv.DictReader(m, delimiter="\t"), ids, 6, n)
            finally:
                p.VERSION = previous
            native = {k: result[k] for k in ("C", "D", "n")}
            native.update(summary_sha256=sha(summary), marker_sha256=sha(markers))
        else:
            native = v.native(work, binary, profiles, run, fasta, n)
        digest = sha(fasta)
        require(n == metrics["records"] and digest == measurement["outputs"][fasta.name], "catalog changed")
        bases = sum(len(seq) for _, _, seq in worker.ev.read_fasta(fasta))
        row = dict(run=run, build=build, catalog=kind, bases=bases, **metrics, **native, fasta_sha256=digest)
        rows.append(row)
        print(run, build, kind, {k: val for k, val in row.items() if "sha256" not in k}, flush=True)
    require(sha(binary) == tools["scorer_sha256"] and sha(mm) == tools["minimap2_sha256"], "tools changed")
    (out/"scores.json").write_bytes(plan.encode(dict(tools=tools, rows=rows)))


def hits(worker, paf, ids):
    partials = defaultdict(list)
    complete = defaultdict(set)
    for h in worker.ev.parse_paf(paf):
        if (h["target"] not in ids or h["identity"] < .95 or h["block"] < 100
                or 10*(h["qend"]-h["qstart"]) < 9*h["qlen"]):
            continue
        if 10*(h["tend"]-h["tstart"]) >= 9*h["tlen"]:
            complete[h["query"]].add(h["target"])
        else:
            partials[h["query"]].append(h)
    return {q: a for q, a in partials.items() if q not in complete}, complete


def complementary(alignments):
    """Choose the pair covering the most distinct target bases. Ignore nested alignments."""
    best = None
    for left in alignments:
        for right in alignments:
            if (left["query"] == right["query"] or left["tstart"] >= right["tstart"]
                    or left["tend"] >= right["tend"]):
                continue
            span = right["tend"]-left["tstart"]
            gap = right["tstart"]-left["tend"]
            key = (span-max(0, gap), span, left["matches"]+right["matches"], left["query"], right["query"])
            if best is None or key > best[0]:
                best = key, left, right
    return best


def oriented(name, strand):
    return int(name[1:]) * (1 if strand == "+" else -1)


def graph_data(out, queries):
    paths, edges, seq, mass = {}, defaultdict(set), {}, {}
    with (out/"graph.gfa").open() as stream:
        for line in stream:
            row = line.rstrip().split("\t")
            if row[0] == "P" and row[1] in queries:
                paths[row[1]] = [oriented(x[:-1], x[-1]) for x in row[2].split(",")]
            elif row[0] == "L":
                a, b = oriented(*row[1:3]), oriented(*row[3:5])
                edges[a].add(b)
                edges[-b].add(-a)
            elif row[0] == "S":
                i = int(row[1][1:])
                seq[i], mass[i] = row[2], int(row[3][5:])
    need = {x for path in paths.values() for x in (*path[-12:], *(-i for i in path[:12]))}
    votes = defaultdict(dict)
    with (out/"links.tsv").open() as stream:
        for line in stream:
            a, b, n = map(int, line.split())
            if a in need:
                votes[a][b] = n
            if -b in need:
                votes[-b][-a] = n
    info = {}
    with (out/"tips.tsv").open() as stream:
        for line in stream:
            a, span, support, fragments, weak, repeated = map(int, line.split())
            if a in need:
                info[a] = mass[abs(a)]/span, support, fragments, weak, repeated
    return paths, edges, seq, votes, info


def reaches(edges, a, b, limit=8):
    seen, todo = {a}, {a}
    for i in range(1, limit+1):
        todo = {z for h in todo for z in edges.get(h, ()) if z not in seen}
        if b in todo:
            return i
        if not todo or len(todo) > 4096:
            return 0
        seen.update(todo)
    return 0


def oriented_seq(seq, x):
    return seq[x] if x > 0 else seq[-x].translate(str.maketrans("ACGT", "TGCA"))[::-1]


def flank(path, seq, k):
    for i in range(1, min(12, len(path))+1):
        if len(seq[abs(path[-i])]) > 2*k:
            return path[-i:]
    return []


def reverse(path):
    return [-x for x in reversed(path)]


def trace(start, seq, edges, votes, k, fold):
    """Screen for opportunity, before the walker's adjacency and cycle vetoes."""
    path = [start]
    for _ in range(12):
        arms = edges[path[-1]]
        if not 1 <= len(arms) <= 64:
            return []
        best = sorted(((votes[start].get(x, 0), x) for x in arms), reverse=True)
        n, x = best[0]
        rival = best[1][0] if len(best) > 1 else 0
        if n < 3 or rival > (0 if fold is None else n//fold):
            return []
        if any(abs(z) == abs(x) for z in path):
            return []
        path.append(x)
        if len(seq[abs(x)]) > 2*k:
            return path
    return []


def diagnosis(work, run):
    require(run in DEV, "development only")
    worker = v.frozen(work)
    dest = work/run
    out = dest/"diagnosis"
    partial, complete = hits(worker, dest/"baseline/full.paf", set(r.read(dest/"eligible.json")))
    require(len(partial) == r.read(dest/"baseline/scores.json")["rows"][0]["partial"], "partial count")
    with (out/"report.tsv").open() as stream:
        k = int(dict(csv.reader(stream, delimiter="\t"))["k"])
    paths, edges, seq, links, info = graph_data(out, partial)
    covered = set().union(*complete.values())
    by_target = defaultdict(list)
    counts = Counter(partials=len(partial))
    for q, alignments in partial.items():
        targets = {h["target"] for h in alignments}
        counts["redundant"] += targets <= covered
        counts["multi_target"] += len(targets) > 1
        for h in alignments:
            if h["target"] not in covered:
                by_target[h["target"]].append(h)
        if not targets <= covered:
            ends = (-paths[q][0], paths[q][-1])
            counts["open"] += any(edges[x] for x in ends)
            counts["simple_exit"] += any(len(edges[x]) == 1 and links[x].get(next(iter(edges[x])), 0) >= 2
                                         for x in ends)
    counts["uncovered_targets"] = len(by_target)
    pairs = []
    for t, alignments in sorted(by_target.items()):
        best = complementary(alignments)
        if best is None:
            continue
        (union, span, *_), left, right = best
        counts["complementary"] += 1
        if 10*span < 9*left["tlen"]:
            continue
        counts["span90"] += 1
        counts["union90"] += 10*union >= 9*left["tlen"]
        gap = right["tstart"]-left["tend"]
        counts["positive_gap"] += gap > 0
        def path(h):
            walk = paths[h["query"]]
            return walk if h["strand"] == "+" else [-x for x in reversed(walk)]
        u, w = path(left), path(right)
        a, b = u[-1], w[0]
        shared = bool(set(u) & set(w))
        steps = reaches(edges, a, b)
        counts["shared"] += shared
        counts["reachable"] += not shared and steps > 0
        counts["no_route8"] += not shared and steps == 0
        counts["reachable_four_votes"] += not shared and steps > 0 and links[a].get(b, 0) >= 4
        n = links[a].get(b, 0)
        dead = not edges[a] and not edges[-b]
        d1, d2 = info[a][0], info[-b][0]
        def unique(x):
            return sum(v >= 2 and not edges[-z] for z, v in links[x].items()) == 1
        unique_link = dead and n >= 2 and unique(a) and unique(-b)
        consistent = min(d1, d2) >= 1.5 and max(d1, d2) <= 3*min(d1, d2)
        lhs, rhs = oriented_seq(seq, a), oriented_seq(seq, b)
        exact = max((i for i in range(1, min(len(lhs), len(rhs), 50)+1) if lhs.endswith(rhs[:i])), default=0)
        counts["dead_pair"] += dead
        counts["voted"] += dead and n > 0
        counts["unique_link"] += unique_link
        counts["consistent"] += unique_link and consistent
        counts["exact6"] += unique_link and consistent and exact >= 6
        counts["exact16"] += dead and consistent and exact >= 16
        screened = False
        l, h = flank(u, seq, k), flank(reverse(w), seq, k)
        if l and h and links[l[0]].get(-h[0], 0) >= 3:
            counts["flank_votes"] += 1
            low, high = sorted(info[x][1] for x in (l[0], h[0]))
            if low >= 2 and high <= 3*low:
                counts["flank_depth"] += 1
                for fold, name in [(None, "exclusive"), (2, "twofold"), (4, "fourfold")]:
                    forward = trace(l[0], seq, edges, links, k, fold)
                    back = trace(h[0], seq, edges, links, k, fold)
                    if forward[:len(l)] == l and back[:len(h)] == h and forward == reverse(back):
                        counts[name] += 1
                        crowded = any(len(edges[z]) > 8 for z in forward[:-1]+back[:-1])
                        counts[name+"_crowded"] += crowded
                        if fold == 4:
                            screened = crowded
        pairs.append(dict(target=t, gap=gap, shared=int(shared), steps=steps, votes=n, dead=int(dead),
                          unique=int(unique_link), depth=int(consistent), exact=exact, a=a, b=b,
                          left=left["query"], right=right["query"], screened=int(screened)))
    write_table(out/"pairs.tsv", pairs)
    print(run, dict(counts), flush=True)
    (out/"counts.json").write_bytes(plan.encode(dict(run=run, **counts)))


def write_table(path, rows):
    fields = list(dict.fromkeys(k for x in rows for k in x))
    # Keep optional metrics and trial IDs ahead of a populated final column.
    if "records" in fields:
        fields.remove("records")
        fields.append("records")
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


PANEL_SHA = "8b092f224b3606e033521c350824ecd031bd20a22cb1f70940d9562d259ec911"


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def archived(state):
    """Authenticate the two parent/selection pairs, including all original trials."""
    evidence = p.EVIDENCE
    path = evidence/"phase1_panel.json"
    require(sha(path) == PANEL_SHA, "panel manifest")
    index = r.read(path)
    hashes = index["sha256"]
    require(index["cutoff"]["snapshot_sha256"] == panel.SNAPSHOT and
            all(sha(evidence/name) == digest for name, digest in hashes.items()), "changed Phase 1 files")
    full, selected, main, extra, _ = panel.l.previous(
        evidence, hashes["phase1_completeness.json"], hashes["phase1_longest.json"])
    bacteria = read_table(evidence/"phase1_bacteria.tsv")
    subsets = read_table(evidence/"phase1_bacteria_selected.tsv")
    info = r.read(evidence/"phase1_bacteria.json")
    require(info["package_sha256"] == campaign.PACKAGE and info["minimap2_source_sha256"] == panel.l.MM_SOURCE
            and info["index"]["sha256"] == panel.INDEX_SHA
            and info["tsv_sha256"] == hashes["phase1_bacteria.tsv"]
            and info["selected"]["tsv_sha256"] == hashes["phase1_bacteria_selected.tsv"], "CDS study")
    require(panel.l.compare(full, selected)[0] == list(p.PANEL)
            and panel.bacterial_compare(bacteria, subsets)[0] == list(p.BACTERIA), "incomplete panel")
    panel.check_calls(bacteria+subsets, info)
    for row in full+selected:
        panel.check_native(row, p.EUK_DB, 6 if row["run"] == p.CILIATE else 1)
    inputs = {**extra["inputs"], **info["inputs"]}
    for row in full+bacteria:
        run, tool = row["run"], row["tool"]
        trial = panel.identity(state, run, tool)
        require(all(row[k] == value for k, value in trial.items()) and
                int(row.get("targets", row.get("eligible"))) == inputs[run]["targets"]
                and row["status"] == "ok", "unmatched receipt or targets")
    require(all(main["qc"][run] == inputs[run]["qc"] for run in p.PANEL), "different QC")
    return full+bacteria, selected+subsets, inputs


def match_input(run, local, archived_input, receipts):
    q, e = local["qc"], local["expression"]
    mates = q["samples"][str(plan.TARGET)]["sha256"]
    require(q["run"] == run and q["seed"] == plan.SEED and q["raw"] == p.SAMPLES[run]["raw"]
            and local["receipt"] == campaign.digest(receipts["qc-"+run])
            and e["eligible_sha256"] == archived_input["eligible_sha256"]
            and e["eligible"] == archived_input["targets"]
            and local["refs"] == archived_input["references"]
            and p.SAMPLES[run]["accession"] == archived_input["accession"]
            and archived_input.get("mates_sha256", mates) == mates, "different inputs for "+run)


def transitions(worker, before, after, ids, references):
    """Target turnover is based on the existence of a hit, independent of assignment ties."""
    partial, base = hits(worker, before, ids)
    remaining, final = hits(worker, after, ids)
    old, new = set().union(*base.values()), set().union(*final.values())
    gained, lost = new-old, old-new
    pieces = defaultdict(set)
    for q, alignments in partial.items():
        for h in alignments:
            pieces[h["target"]].add(q)
    extra = set()
    for h in worker.ev.parse_paf(after):
        if (h["target"] in lost and h["identity"] >= .95 and h["block"] >= 100
                and 10*(h["tend"]-h["tstart"]) >= 9*h["tlen"]
                and 10*(h["qend"]-h["qstart"]) < 9*h["qlen"]):
            extra.add(h["target"])
    still_partial = {h["target"] for a in remaining.values() for h in a}
    # Secondary alignment limits can exchange IDs of identical RNAs.
    # This is a sensitivity analysis only. Never collapse the scored targets.
    covered = old | new
    ref = {key: seq for key, _, seq in worker.ev.read_fasta(references) if key in covered}
    old_seq, new_seq = ({ref[x] for x in targets} for targets in (old, new))
    swapped = {ref[x] for x in gained} & {ref[x] for x in lost}
    return dict(gained=len(gained), from_partial=len(gained & pieces.keys()),
                from_multiple=sum(len(pieces[t]) > 1 for t in gained),
                lost=len(lost), lost_extra=len(extra), lost_partial=len((lost-extra) & still_partial),
                gained_sequences=len(new_seq-old_seq), lost_sequences=len(old_seq-new_seq),
                exchanged_ids=sum(ref[x] in swapped for x in lost),
                gained_sha256=plan.digest(plan.encode(sorted(gained))),
                lost_sha256=plan.digest(plan.encode(sorted(lost))))


def rates(row):
    n = int(row["records"])
    row["chimera_pct"] = f'{100*int(row["chimera"])/n:.6f}'
    if row.get("matches", "") != "":
        require(row["bi90_f1_pct"] == f'{200*int(row["matches"])/(n+int(row["targets"])):.8f}', "F1")
        row["partial_pct"] = f'{100*int(row["partial"])/n:.6f}'
    else:
        row["cds_pct"] = f'{100*int(row["cds"])/int(row["targets"]):.8f}'
    return row


def exchange_audit(worker, dest, kind):
    """For exchanged IDs, compare the actual queries hitting the same reference sequence."""
    ids = set(r.read(dest/"eligible.json"))
    ref = {key: seq for key, _, seq in worker.ev.read_fasta(dest/"rna.fna.gz") if key in ids}
    graphs = [hits(worker, dest/build/(kind+".paf"), ids)[1] for build in BUILDS]
    old, new = [set().union(*g.values()) for g in graphs]
    shared = {ref[k] for k in old-new} & {ref[k] for k in new-old}
    result = []
    for seq in sorted(shared):
        family = {k for k, v in ref.items() if v == seq}
        queries = []
        for label, graph in zip(BUILDS, graphs, strict=True):
            keys = {q for q, targets in graph.items() if targets & family}
            queries.append({s for k, _, s in worker.ev.read_fasta(dest/label/(kind+".fa")) if k in keys})
        result.append(dict(length=len(seq), eligible=len(family), lost=len((old-new) & family),
                           gained=len((new-old) & family), queries=list(map(len, queries)),
                           same_queries=len(queries[0] & queries[1])))
    return result


def check_measurement(work, run, build, suffix=""):
    dest = work/run
    out = dest/(build+suffix)
    data = r.read(out/"measurement.json")
    require(data["input_sha256"] == sha(dest/"input.json") and data["binary_sha256"] == sha(work/build)
            and data["outputs"] == {name: sha(out/name) for name in v.OUTPUTS}
            and data["seconds"] > 0 and data["rss_bytes"] > 0, "changed timed data")
    with (out/"report.tsv").open() as f:
        stats = dict(csv.reader(f, delimiter="\t"))
    data["timing_ms"] = v.stages(out, data)
    data["report_without_time"] = plan.digest(plan.encode(
        {k: val for k, val in stats.items() if not k.endswith("_ms")}))
    data["storage"] = stats["fragment_storage"]
    return data


def checked_rows(work, worker, run, build, tools):
    dest = work/run
    out = dest/build
    first = check_measurement(work, run, build)
    warm = check_measurement(work, run, build, "-repeat")
    v.compare(warm, first)
    require(first["report_without_time"] == warm["report_without_time"], "repeat report changed")
    data = r.read(out/"scores.json")
    require(tools == data["tools"], "scoring binaries")
    full, rep = rows = data["rows"]
    require(r.subset(out/"full.fa", out/"rep.fa", out/"map.tsv", full["fasta_sha256"],
                     full["records"]) == rep["records"], "subset")
    for row, kind in zip(rows, ("full", "rep"), strict=True):
        row["genetic_code"] = 11 if run in p.BACTERIA else 6 if run == p.CILIATE else 1
        require((row["run"], row["build"], row["catalog"]) == (run, build, kind)
                and row["fasta_sha256"] == first["outputs"][kind+".fa"]
                and row["summary_sha256"] == sha(out/(kind+".summary"))
                and row["marker_sha256"] == sha(out/(kind+".markers")), "changed score")
        rates(row)
        if run in p.PANEL:
            paf = out/(kind+".paf")
            require(sha(paf) == row["rna_paf_sha256"], "changed PAF")
            ids = set(r.read(dest/"eligible.json"))
            bi = worker.oto.summarize(paf, ids)
            require(bi["bi90"]["one_to_one"] == row["matches"] and len(ids) == row["targets"],
                    "bilateral hits")
            row["matches95"] = bi["bi95"]["one_to_one"]
            row["bi95_f1_pct"] = f'{200*row["matches95"]/(row["records"]+row["targets"]):.8f}'
            if build == "final":
                row.update(transitions(worker, dest/"baseline"/paf.name, paf, ids, dest/"rna.fna.gz"))
        seen = set()
        for _, _, seq in worker.ev.read_fasta(out/(kind+".fa")):
            seen.add(min(seq, seq.translate(COMPLEMENT)[::-1]))
        row["duplicates"] = row["records"]-len(seen)
    full.update(seconds=first["seconds"], rss_bytes=first["rss_bytes"],
                repeat_seconds=warm["seconds"], repeat_rss_bytes=warm["rss_bytes"])
    return rows, dict(first=first, repeat=warm)


COMPLEMENT = str.maketrans("ACGT", "TGCA")
CORE = """records targets matches bi90_f1_pct partial partial_pct cds cds_pct short short_targets short_hits
          chimera chimera_pct C D n fasta_sha256""".split()


def comparison(rows, archive, selected):
    """Keep local representatives separate from each named longest-subset method."""
    result = {}
    catalog = "rep" if selected else "full"
    for row in rows:
        if row["build"] != "final" or row["catalog"] != catalog:
            continue
        run = row["run"]
        require((run, "mintx") not in result, "duplicate local cell")
        cell = dict(run=run, tool="mintx", catalog="representative" if selected else "full",
                    source="local", **{k: row.get(k, "") for k in CORE})
        if not selected:
            cell.update(seconds=row["repeat_seconds"], rss_bytes=row["repeat_rss_bytes"])
        result[run, "mintx"] = cell
    for row in archive:
        run, label = row["run"], row["tool"]
        if label in ("mintx-v3", p.REP):
            continue
        tool = label.removesuffix("-longest")
        require((run, tool) not in result and label.endswith("-longest") == selected, "duplicate or wrong subset")
        cell = dict(run=run, tool=tool, catalog="longest" if selected else "full",
                    source="phase1", trial=row["trial"], records=row["records"],
                    targets=row.get("targets", row.get("eligible")), matches=row.get("matches", ""),
                    bi90_f1_pct=row.get("f1", ""), partial=row.get("partial", ""), cds=row.get("recovered", ""),
                    short=row.get("short", ""), short_targets=row.get("short_cds", ""),
                    short_hits=row.get("short_cds_recovered", ""), chimera=row["chimera_candidates"],
                    C=row["C"], D=row["D"], n=row["n"], fasta_sha256=row["assembly_sha256"])
        require(int(cell["targets"]) == int(result[run, "mintx"]["targets"]), "panel target mismatch")
        if not selected:
            cell.update(seconds=row["seconds"], rss_bytes=row["sampled_group_rss_bytes"])
        result[run, tool] = rates(cell)
    tools = ("mintx", "translig", "rnaspades") + (() if selected else ("rnabloom",))
    keys = [(run, tool) for run in RUNS for tool in tools]
    require(set(result) == set(keys), "incomplete comparison")
    return [result[key] for key in keys]


FINAL = "d2d7c99a4a5ca8b22d9ac28cef216731bf16ae99a8dc2c47da9d8344678a485b"
NEW = "crates/mintx-v3/src/fragment_recovery.rs"
STEM = "v3_fragment_"
FILES = [
    "bench/test_v3_fragment_recovery.py", "bench/v3_fragment_recovery.py",
    NEW, PATHS, "crates/mintx-v3/src/tests.rs", "tests/cli_v3.rs",
    "docs/v3.md", "docs/v3_fragment_recovery.md",
    "docs/evidence/v3_fragment_recovery.json", "docs/evidence/v3_fragment_recovery.tsv",
    "docs/evidence/v3_fragment_panel.tsv", "docs/evidence/v3_fragment_selected.tsv",
    "docs/evidence/v3_fragment_diagnosis.tsv",
]


def baseline_edits(saved):
    """Store only the line changes needed to reconstruct this supplied baseline."""
    from difflib import SequenceMatcher
    edits = {}
    for name in (PATHS, "crates/mintx-v3/src/tests.rs", "tests/cli_v3.rs"):
        current = (plan.ROOT/name).read_text().splitlines(True)
        old = (saved/name).read_text().splitlines(True)
        edits[name] = [[i, j, "".join(old[a:b])] for tag, i, j, a, b in
                       SequenceMatcher(None, current, old, autojunk=False).get_opcodes() if tag != "equal"]
    return edits


def restore(dest, edits):
    files = plan.source_files()
    require(plan.source_hash(files) == FINAL, "wrong candidate source")
    dest.mkdir()
    for name in files:
        if name == NEW:
            continue
        target = dest/name
        target.parent.mkdir(exist_ok=True, parents=True)
        source = plan.ROOT/name
        if name in edits:
            lines = source.read_text().splitlines(True)
            for i, j, old in reversed(edits[name]):
                lines[i:j] = [old]
            target.write_text("".join(lines))
        else:
            shutil.copyfile(source, target)
    original = {name: sha(dest/name) for name in files if name != NEW}
    require(plan.source_hash(original) == BASE, "baseline reconstruction")
    return original


def build(work):
    from datetime import datetime
    source = work/"original"
    evidence = r.read(p.EVIDENCE/(STEM+"recovery.json"))
    original = restore(source, evidence["baseline_edits"])
    require(original == evidence["baseline_files"], "different supplied copy")
    (work/"baseline.json").write_bytes(plan.encode(original))
    def compile_binary(root, label):
        # Same package versions in two source trees can reuse a stale
        # executable if their Cargo fingerprints share a target directory.
        target = work/("build-"+label)
        target.mkdir()
        subprocess.run(["cargo", "build", "--locked", "--offline", "--release", "-j", "4",
                        "--target-dir", target, "-p", "mintx"], cwd=root, check=True)
        shutil.copy2(target/"release/mintx", work/label)

    compile_binary(source, "baseline")
    path = source/PATHS
    original_text = path.read_text()
    try:
        path.write_text(probe_source(original_text))
        compile_binary(source, "probe")
    finally:
        path.write_text(original_text)
    compile_binary(plan.ROOT, "final")
    (work/"final.json").write_bytes(plan.encode(plan.source_files()))
    freeze = dict(source=FINAL, executable=sha(work/"final"), freeze=datetime.now().astimezone().isoformat(),
                  development=DEV, reserved=RUNS[:2])
    (work/"frozen.json").write_bytes(plan.encode(freeze))
    verify_builds(work)


def verify_builds(work):
    freeze = r.read(work/"frozen.json")
    require(len({sha(work/label) for label in (*BUILDS, "probe")}) == 3, "reused executable")
    for label, expected in zip(BUILDS, (BASE, FINAL), strict=True):
        files = r.read(work/(label+".json"))
        root = work/"original" if label == "baseline" else plan.ROOT
        require(plan.source_hash(files) == expected and all(sha(root/f) == h for f, h in files.items()),
                "changed "+label+" sources")
    require(freeze["source"] == FINAL == plan.source_hash(plan.source_files()) and
            freeze["executable"] == sha(work/"final"), "candidate changed after freeze")
    return freeze


def run_one(work, run):
    verify_builds(work)
    dest = work/run
    require(not dest.exists(), "use a fresh run directory")
    fetch(work, run)
    sample(work, run)
    for label in BUILDS:
        v.assemble(work, run, label)
    for label in (BUILDS if RUNS.index(run) % 2 else reversed(BUILDS)):
        v.assemble(work, run, label, "-repeat")
    for label in BUILDS:
        score(work, run, label)
    if run in DEV:
        probe(work, run)
        diagnosis(work, run)
    # Delete only the verified reads for this run in the private replay.
    for i in (1, 2):
        (dest/f"{run}_{i}.fastq.gz").unlink()
        for size in (plan.SMALL, plan.TARGET):
            (dest/"reads"/f"{size}_{i}.fq").unlink()


def verify_run(work, run, tools, archived_inputs, state):
    """Verify before aggregating and again after large FASTQ files have been retired."""
    worker = v.frozen(work)
    dest = work/run
    src = r.read(dest/"input.json")
    match_input(run, src, archived_inputs[run], state["receipts"])
    require(sha(dest/"eligible.json") == src["expression"]["eligible_sha256"]
            and all(sha(dest/name) == digest for name, digest in src["refs"].items()), "changed targets")
    rows = []
    record = dict(input=src, repeat_order=list(BUILDS if RUNS.index(run) % 2 else reversed(BUILDS)))
    for label in BUILDS:
        measured, record[label] = checked_rows(work, worker, run, label, tools)
        rows.extend(measured)
    for before, after in zip(rows[:2], rows[2:], strict=True):
        require(before["targets"] == after["targets"] == src["expression"]["eligible"]
                and before["short_targets"] == after["short_targets"], "different denominators")
        if run in p.BACTERIA:
            fields = ["fasta_sha256", "genome_paf_sha256", "recovered_sha256", "marker_sha256"]
            require(all(before[k] == after[k] for k in fields), "changed bacterial results")
        elif after["exchanged_ids"]:
            kind = after["catalog"]
            record.setdefault("exchanges", {})[kind] = exchange_audit(worker, dest, kind)
    if run in p.BACTERIA:
        a, b = [record[label]["first"]["outputs"] for label in BUILDS]
        require(all(a[k] == b[k] for k in v.OUTPUTS if k != "report.tsv"), "bacterial catalogs")
        require(record["baseline"]["first"]["report_without_time"] ==
                record["final"]["first"]["report_without_time"], "bacterial reports")
    return rows, record


def sensitivity(rows, kind):
    """Separate changes in assignment counts from turnover of target IDs."""
    cells = {(x["run"], x["build"]): x for x in rows if x["catalog"] == kind}

    def group(runs):
        before = [cells[run, "baseline"] for run in runs]
        after = [cells[run, "final"] for run in runs]
        gains = sum(x["gained"] for x in after)
        losses = sum(x["lost"] for x in after)
        seq_gains = sum(x["gained_sequences"] for x in after)
        seq_losses = sum(x["lost_sequences"] for x in after)

        def delta(field):
            return [float(y[field])-float(x[field]) for x, y in zip(before, after, strict=True)]

        return dict(runs=runs, matches=int(sum(delta("matches"))), f1_pp=fmean(delta("bi90_f1_pct")),
                    bi95_pp=fmean(delta("bi95_f1_pct")), gained=gains, lost=losses,
                    double_loss=gains-2*losses, break_even=gains/losses if losses else None,
                    gained_sequences=seq_gains, lost_sequences=seq_losses,
                    double_sequence_loss=seq_gains-2*seq_losses)

    return dict(all=group(list(p.PANEL)), reserved=group(list(RUNS[:2])),
                outside_development=group([run for run in p.PANEL if run not in DEV]),
                matched=group([run for run in p.PANEL if p.SAMPLES[run]["reference_comparison"] == "matched label"]),
                leave_one_out={run: group([x for x in p.PANEL if x != run]) for run in p.PANEL})


def report(work):
    freeze = verify_builds(work)
    state = panel.cutoff(r.read(work/"state.json"))
    full, selected, inputs = archived(state)
    rows, runs, diagnostics = [], {}, []
    tools = dict(scorer_sha256=sha(work/"baseline"), minimap2_sha256=sha(work/"minimap2-2.31/minimap2"))
    for run in RUNS:
        measured, runs[run] = verify_run(work, run, tools, inputs, state)
        rows.extend(measured)
        print("verified", run, flush=True)
        if run in DEV:
            path = work/run/"diagnosis"
            counts = r.read(path/"counts.json")
            require(counts["run"] == run and counts["partials"] == measured[0]["partial"]
                    and counts["span90"] == counts["shared"]+counts["reachable"]+counts["no_route8"],
                    "development targets")
            pairs = read_table(path/"pairs.tsv")
            require(len(pairs) == counts["span90"] and
                    sum(int(x["screened"]) for x in pairs) == counts["fourfold_crowded"], "flank screen")
            dest = work/run
            ids = set(r.read(dest/"eligible.json"))
            _, complete = hits(v.frozen(work), dest/"final/full.paf", ids)
            targets = set().union(*complete.values())
            recovered = [x for x in pairs if x["target"] in targets]
            counts.update(recovered=len(recovered), recovered_screened=sum(int(x["screened"]) for x in recovered),
                          recovered_dead=sum(int(x["dead"]) for x in recovered),
                          recovered_connected=sum(int(x["shared"])+int(x["steps"]) > 0 for x in recovered))
            for name in v.OUTPUTS:
                if name != "report.tsv":
                    require(sha(path/name) == sha(work/run/"baseline"/name), "probe differs")
            runs[run]["diagnosis"] = {name: sha(path/name) for name in
                                      ("graph.gfa", "tips.tsv", "links.tsv", "pairs.tsv")}
            diagnostics.append(counts)
    tables = dict(recovery=rows, panel=comparison(rows, full, False),
                  selected=comparison(rows, selected, True), diagnosis=diagnostics)
    evidence = dict(files=FILES, version="0.7.0", supplied_head="39792cd54dd6ef4a2c4d423d2c957e83d544996d",
                    source_sha256=dict(baseline=BASE, final=FINAL), freeze=freeze,
                    driver_sha256=sha(Path(__file__)), threads=4, pairs=plan.TARGET, seed=plan.SEED,
                    baseline_files=r.read(work/"baseline.json"), baseline_edits=baseline_edits(work/"original"),
                    binaries_sha256={label: sha(work/label) for label in (*BUILDS, "probe")},
                    scoring=tools, minimap2_source_sha256=panel.l.MM_SOURCE,
                    markers={db.name: db.sha256 for db in (p.EUK_DB, p.BACTERIAL_DB)},
                    bacterial_index_sha256=sha(work/panel.INDEX),
                    phase1=dict(snapshot=panel.SNAPSHOT, limit=panel.LIMIT, package=campaign.PACKAGE,
                                manifest=PANEL_SHA, lock=p.LOCK_SHA, pairs=plan.TARGET, seed=plan.SEED),
                    protocol="docs/v3_fragment_recovery.md", runs=runs)
    evidence["inputs"] = {}
    for run, rec in runs.items():
        src = rec.pop("input")
        sample = p.SAMPLES[run]
        evidence["inputs"][run] = dict(
            accession=sample["accession"], reference_comparison=sample["reference_comparison"],
            raw_sha256=[x["sha256"] for x in src["qc"]["raw"]],
            mates_sha256=src["qc"]["samples"][str(plan.TARGET)]["sha256"],
            eligible_sha256=src["expression"]["eligible_sha256"], targets=src["expression"]["eligible"],
            references=src["refs"], command_sha256=src["commands"], qc_receipt_sha256=src["receipt"],
            qc=inputs[run]["qc"])
    evidence["scoring_sources"] = {name: sha(plan.ROOT/"bench"/name) for name in
                                   ("v3_redundancy.py", "phase1_panel.py", "phase1_worker.py",
                                    "phase1_completeness.py", "phase1_representatives.py")}
    evidence["sensitivity"] = {kind: sensitivity(rows, kind) for kind in ("full", "rep")}
    evidence["tables"] = {}
    for name, data in tables.items():
        path = work/(STEM+name+".tsv")
        write_table(path, data)
        evidence["tables"][path.name] = dict(rows=len(data), sha256=sha(path))
    (work/(STEM+"recovery.json")).write_bytes(plan.encode(evidence))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "init", "run", "report"))
    parser.add_argument("work", type=Path)
    parser.add_argument("runs", nargs="*")
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(work.is_dir() and not work.is_relative_to(plan.ROOT) and not work.stat().st_mode & 0o077,
            "private scratch outside the source tree required")
    require(all(x in RUNS for x in args.runs) and len(set(args.runs)) == len(args.runs)
            and (args.action == "run") == bool(args.runs), "specify distinct Phase 1 runs for run only")
    if args.action == "build":
        build(work)
    elif args.action == "init":
        verify_builds(work)
        state = panel.cutoff(p.snapshot(limit=panel.LIMIT))
        archived(state)
        (work/"state.json").write_bytes(plan.encode(state))
        r.package(work)
        v.frozen(work)
    elif args.action == "run":
        for run in args.runs:
            require(shutil.disk_usage(work).free > 30*2**30 and
                    sum(x.stat().st_size for x in work.rglob("*") if x.is_file()) < 38*2**30,
                    "insufficient scratch headroom")
            run_one(work, run)
    else:
        report(work)


if __name__ == "__main__":
    main()
