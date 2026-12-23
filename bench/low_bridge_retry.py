"""Disposable default vs selected-bridge retry, paired release runs and frozen scoring."""
import argparse
import csv
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

if __package__:
    from . import low_expression_attrition as exact
    from .evaluate_real_rnaseq_assemblies import read_reference_transcripts
else:
    import low_expression_attrition as exact
    from evaluate_real_rnaseq_assemblies import read_reference_transcripts

panel = exact.panel
TARGETS = Path("docs/evidence/v3_low_bridge_retry_targets.tsv")
REPEAT = {"SRR11214545", "SRR27930027"}
MODES = ("base", "candidate")


def build(root, tests=False):
    source = root / "candidate"
    source.mkdir()
    for name in ("Cargo.lock", "Cargo.toml"):
        shutil.copyfile(name, source / name)
    for name in ("crates", "src"):
        shutil.copytree(name, source / name)
    exact.run("patch", "-s", "-F0", "-p1", "-i", Path("bench/low_bridge_retry.patch").resolve(), cwd=source)
    shutil.copyfile("bench/low_bridge_retry.rs", source / "crates/mintx-v3/src/paths/retry.rs")
    common = ("--locked", "--offline", "-j4")
    bins = {}
    for tag, cwd in zip(MODES, (Path.cwd(), source)):
        target = root / (tag + "-target")
        env = dict(os.environ, CARGO_TARGET_DIR=str(target))
        if tests:
            if tag == "candidate":
                subprocess.run(["cargo", "test", *common, "-p", "mintx-v3", "--lib"],
                               cwd=cwd, env=env, stdout=sys.stderr, check=True)
        else:
            exact.run("cargo", "build", "--release", *common, "--bin", "mintx", cwd=cwd, env=env)
            bins[tag] = target / "release/mintx"
            print(tag, panel.digest(bins[tag]), file=sys.stderr)
    return bins


def order(offset, iteration):
    return MODES[::-1] if (offset + iteration) % 2 else MODES


def run(binary, tmp, tag, files):
    fasta, report = tmp / f"{tag}.fa", tmp / f"{tag}.report"
    command = [binary, "assemble", "-1", files[0].resolve(), "-2", files[1].resolve(),
               "-t", "4", "-o", fasta, "--report", report, "--scratch-dir", tmp]
    log = tmp / (tag + ".log")
    with log.open("wb") as err:
        start = time.perf_counter()
        with subprocess.Popen(command, cwd=tmp, stderr=err, stdout=sys.stderr) as child:
            _, status, usage = os.wait4(child.pid, 0)
            wall = time.perf_counter() - start
            child.returncode = os.waitstatus_to_exitcode(status)
    if child.returncode:
        raise RuntimeError(log.read_text())
    rss = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    data = dict(csv.reader(report.read_text().splitlines(), delimiter="\t"))
    trace = [s for s in log.read_text().splitlines() if s.startswith(("retry ", "retry-summary "))]
    return data, trace, (wall, usage.ru_utime + usage.ru_stime, rss)


def benchmark(bins, tmp, files, row, offset):
    n = 4 if row["sample"] in REPEAT else 1
    times = defaultdict(list)
    stable = {}
    stats = dict(repeats=n, first=order(offset, 0)[0])
    for i in range(-1, n):
        for tag in order(offset, i):
            report, trace, usage = run(bins[tag], tmp, tag, files)
            path = tmp / f"{tag}.fa"
            expected = row if tag == "base" else dict(row, outputs=report["output_records"],
                                                        sha256=panel.digest(path))
            sha = exact.check_release(path, report, expected)
            fields = ("k min_len graph_nodes observed_edges unitigs fragment_links "
                      "fragment_bridges overlap_bridges orf_branch_paths phased_paths splice_paths")
            checks = (sha, trace, {k: report[k] for k in fields.split() +
                                    [f for f in report if f.startswith(("filtered_", "removed_"))]})
            if stable.setdefault(tag, checks) != checks:
                raise ValueError(f"inconsistent {tag} result")
            if i >= 0:
                times[tag].append(usage)
        if stable["base"][2] != stable["candidate"][2]:
            raise ValueError("different graph or standard filters")
        if not (tmp / "candidate.fa").read_bytes().startswith((tmp / "base.fa").read_bytes()):
            raise ValueError("original FASTA bytes changed")
    for tag in MODES:
        stats[tag + "_sha256"] = stable[tag][0]
        for name, values in zip(("wall_s", "cpu_s", "rss_mib"), zip(*times[tag])):
            key = f"{tag}_{name}"
            stats[key] = round(statistics.median(values), 6)
            stats[key + "_runs"] = ",".join(f"{v:.6f}" for v in values)
    return stats, stable["candidate"][1], stable["base"][2]


def pair(a, b):
    def flip(h):
        if h[-1] not in "+-" or int(h[:-1]) < 1:
            raise ValueError("invalid handle")
        return h[:-1] + ("-" if h.endswith("+") else "+")
    reverse = flip(b), flip(a)
    if int(a[:-1]) == int(b[:-1]):
        raise ValueError("same segment")
    return (a, b) if int(a[:-1]) < int(b[:-1]) else reverse


def observations(r):
    if r["links"] == ".":
        return
    for item in r["links"].split(","):
        pos, a, b, votes, bridge, used = item.split(":")
        if a[:-1] != b[:-1] and int(votes) >= 2 and (bridge, used) == ("1", "0"):
            yield item, pair(a, b), int(votes)


def load_targets(coverage):
    # The compact table can supply just the frozen input columns for a quick rerun.
    groups = defaultdict(dict)
    seen = set()
    votes = {}
    count = 0
    with (coverage or TARGETS).open() as src:
        for r in csv.DictReader(src, delimiter="\t"):
            sample, t = r["sample"], r["target"]
            if (sample, t) in seen:
                raise ValueError("duplicate ID")
            seen.add((sample, t))
            if coverage and r["edge"] != "0":
                continue
            if 10 * int(r["covered"]) < 9 * int(r["length"]):
                continue
            links = []
            for item, p, n in observations(r):
                if votes.setdefault((sample, p), n) != n:
                    raise ValueError("inconsistent bridge votes")
                links.append(item)
                count += 1
            if links:
                groups[sample][t] = dict(sample=sample, target=t, length=r["length"], covered=r["covered"],
                                         simplified_runs=r["simplified_runs"], links=",".join(links))
    if (sum(map(len, groups.values())), len(groups), count, len(votes)) != (52, 9, 58, 52):
        raise ValueError("different discovery cohort")
    return groups


def flow(lines, added, graph):
    summary, *rows = lines
    tag, selected, eligible, attempts, emitted = summary.split()
    total = int(graph["fragment_bridges"]) + int(graph["overlap_bridges"])
    if (tag != "retry-summary" or int(selected) != total or int(attempts) != len(rows)
            or not len(rows) <= int(eligible) <= total or int(emitted) != len(added)):
        raise ValueError("retry census mismatch")
    trials = {}
    counts = Counter()
    out = set()
    sparse = 0
    emit = iter(added)
    for line in rows:
        _, a, b, votes, overlap, fragment, status, length, ids = line.split()
        records = [] if ids == "." else ids.split(",")
        if (pair(a, b) != (a, b) or (a, b) in trials or int(votes) < 2 or int(overlap) <= 0
                or fragment not in ("0", "1")
                or not set(records) <= added.keys()):
            raise ValueError("invalid retry")
        sparse += fragment == "0"
        if status == "emit":
            q = next(emit, None)
            if q not in records or added[q] != int(length):
                raise ValueError("missing seed in its output")
        trials[a, b] = (int(votes), overlap, status, length, records)
        counts[status] += 1
        out.update(records)
    if counts["emit"] != len(added) or out != added.keys():
        raise ValueError("missing added record")
    stats = dict(selected=total, voted=int(eligible), attempted=len(rows), sparse=sparse,
                 rejected=len(rows)-len(out),
                 traversed=sum(bool(v[-1]) for v in trials.values()),
                 prior=sum(n for k, n in counts.items() if k.startswith("prior_")),
                 flow=",".join(f"{k}={v}" for k, v in sorted(counts.items())) or ".")
    return stats, trials


def sequences(tmp, base_count):
    seen, added = set(), {}
    n = duplicates = 0
    for n, (q, _, seq) in enumerate(panel.read_fasta(tmp / "candidate.fa"), 1):
        if q != f"tx{n}" or not seq:
            raise ValueError("unexpected record")
        key = min(seq, exact.stages.reverse(seq))
        if n > base_count:
            if key in seen:
                raise ValueError("exact or reverse duplicate")
            added[q] = len(seq)
        duplicates += key in seen
        seen.add(key)
    if n < base_count:
        raise ValueError("missing records")
    return added, duplicates


def audit_hits(paf, genes, eligible, low, added, targets, nmatch):
    # Conservative cDNA proxy. Keep split evidence separate from multi-gene ambiguity.
    spans, full, low_graph = (defaultdict(list), defaultdict(set), defaultdict(set))
    splits, confident, reciprocal, catalog, aligned = (set() for _ in range(5))
    best = {}
    for h in panel.parse_paf(paf):
        if h["identity"] < .95 or h["block"] < 100:
            continue
        q, t = h["query"], h["target"]
        start, end = h["qstart"], h["qend"]
        qc = (end-start) / h["qlen"]
        tc = (h["tend"]-h["tstart"]) / h["tlen"]
        gene = genes[t]
        aligned.add(q)
        if qc >= .90:
            full[q].add(gene)
            if tc >= .90:
                catalog.add(q)
                if t in eligible:
                    reciprocal.add(q)
                if t in low:
                    low_graph[q].add(t)
        if t in targets:
            for key in ((t, q), (t, "*")):
                best[key] = max(best.get(key, ()), (min(qc, tc), tc, qc, q))
        if end-start >= max(100, min(200, int(.25*h["qlen"]))):
            for a, b, g, strand, mq in spans[q]:
                overlap = max(0, min(b, end) - max(a, start))
                if (4*overlap <= min(b-a, end-start) and (g != gene or strand != h["strand"])):
                    splits.add(q)
                    if min(mq, h["mapq"]) >= 5:
                        confident.add(q)
            spans[q].append((start, end, gene, h["strand"], h["mapq"]))
    conflict = {q for q in full if len(full[q]) > 1}
    added = set(added)
    stats = {}
    for k, group in (("split", splits), ("split5", confident), ("conflict", conflict),
                     ("aligned", aligned), ("q90", set(full)), ("bi90", catalog), ("expressed", reciprocal)):
        stats["base_" + k] = len(group - added)
        stats["added_" + k] = len(group & added)
    direct = set().union(*low_graph.values())
    rows = [dict(target=t, edge=True) for t in sorted(direct)]
    exact.stages.assign_edges(rows, low_graph, nmatch)
    return stats, best, {r["target"]: r["assignment"] for r in rows}


def target_rows(targets, trials, best, assignment):
    def hit(v):
        if not v:
            return "."
        _, tc, qc, q = v
        return f"{q}:{qc:.5f}:{tc:.5f}"

    for t, r in sorted(targets.items()):
        results, lengths, records, overlaps = [], [], set(), []
        for _, p, n in observations(r):
            votes, overlap, status, length, ids = trials[p]
            if n != votes:
                raise ValueError("changed votes")
            results.append(status)
            lengths.append(length)
            overlaps.append(overlap)
            records.update(ids)
        yield dict(r, overlap=",".join(overlaps), status=",".join(results), bases=",".join(lengths),
                   crossed=",".join(sorted(records)) or ".",
                   via_bridge=hit(max((best.get((t, q), ()) for q in records), default=())),
                   best=hit(best.get((t, "*"))), assignment=assignment.get(t, "no_edge"))


def evaluate(bins, tmp, inputs, row, offset, catalog, targets):
    if panel.digest(*inputs) != row["inputs_sha256"]:
        raise ValueError("changed reads or quantification")
    eligible, low = panel.expression_groups(inputs[2])
    if (len(eligible), len(low)) != (int(row["eligible"]), int(row["low_eligible"])):
        raise ValueError("expression groups changed")
    timings, trace, graph = benchmark(bins, tmp, inputs, row, offset)
    base = int(row["outputs"])
    added, duplicates = sequences(tmp, base)
    n = base + len(added)
    counts, trials = flow(trace, added, graph)
    index, genes = catalog
    for tag in MODES:
        paf = tmp / (tag + ".paf")
        exact.align(index, tmp / (tag + ".fa"), paf)
        scores, hits = panel.score(paf, eligible, low)
        if tag == "base":
            if any(int(row[k]) != v for k, v in scores.items()):
                raise ValueError("frozen alignment counts changed")
            old = hits
    if not paf.read_bytes().startswith((tmp / "base.paf").read_bytes()):
        raise ValueError("original PAF bytes changed")
    if any(old[k] - hits[k] for k in old):
        raise ValueError("old hit lost")
    if not targets.keys() <= low - old["low90"]:
        raise ValueError("invalid discovery IDs")
    gain = {k + "_gain": len(hits[k] - old[k]) for k in old}
    risks, best, assignments = audit_hits(paf, genes, eligible, low, added, targets, scores["low90"])
    if risks["added_q90"] != gain["query90_gain"] or assignments.keys() != hits["low90"]:
        raise ValueError("query or low hit audit mismatch")
    detail = list(target_rows(targets, trials, best, assignments))
    selected = {p for r in detail for _, p, _ in observations(r)}
    m, b = scores["match90"], int(row["match90"])
    e = len(eligible)
    summary = dict(sample=row["sample"], outputs=n, **scores, added=n-base, **counts,
                   k=graph["k"], min_len=graph["min_len"],
                   species=row["species"].split()[0], pairs=row["pairs"], eligible=e, low=len(low),
                   base_outputs=base, **{"base_" + k: int(row[k]) for k in scores},
                   precision90=m/n, f1_90=2*m/(n+e), base_precision90=b/base, base_f1_90=2*b/(base+e),
                   duplicates=duplicates, lost=0, **gain, **risks, targets=len(detail), bridges=len(selected),
                   bridge_used=sum(bool(trials[p][-1]) for p in selected),
                   crossed=sum(r["crossed"] != "." for r in detail),
                   edges=sum(t in assignments for t in targets),
                   matched=sum(r["assignment"] == "matched" for r in detail), **timings)
    return summary, detail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=dict(panel.libraries()))
    parser.add_argument("--coverage", type=Path, help="derive cohort afresh from full coverage --targets")
    parser.add_argument("--targets", type=Path, help="output compact per-ID trace")
    parser.add_argument("--rust-tests", action="store_true", help="test disposable crate only")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="mintx-retry-") as work:
        root = Path(work).resolve()
        if args.rust_tests:
            build(root, True)
            return
        rows, inputs = exact.frozen()
        groups = load_targets(args.coverage)
        bins = build(root)
        results, details, indexes = [], [], {}
        for offset, row in enumerate(rows):
            sample, species = row["sample"], row["species"]
            if args.sample and sample != args.sample:
                continue
            print(sample, file=sys.stderr, flush=True)
            if species not in indexes:
                index = root / (species.split()[0] + ".mmi")
                exact.run(panel.MM2, "-t", "4", "-x", "asm5", "-d", index, panel.REFS[species])
                indexes[species] = index, read_reference_transcripts(panel.REFS[species])[1]
            with tempfile.TemporaryDirectory(dir=root) as directory:
                stats, detail = evaluate(bins, Path(directory), inputs[sample], row, offset,
                                         indexes[species], groups[sample])
                results.append(stats)
                details.extend(detail)
                print(sample, stats["flow"], file=sys.stderr, flush=True)
    if not args.sample and tuple(sum(r[k] for r in results) for k in
                                 ("low", "base_low90", "base_outputs", "targets", "bridges")) != (
                                     62454, 233, 233492, 52, 52):
        raise ValueError("panel or cohort mismatch")
    if args.targets:
        fields = "sample target length covered simplified_runs links overlap status bases crossed via_bridge best assignment"
        with args.targets.open("w") as dst:
            exact.write(dst, details, fields)
    first = "sample base_sha256 candidate_sha256 outputs match90 match95 low90 added attempted"
    exact.write(sys.stdout, results, first + " " + " ".join(k for k in results[0] if k not in first.split()))


if __name__ == "__main__":
    main()
