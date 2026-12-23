"""Single paired test of auto k versus auto k minus four on the frozen v3 panel."""
import argparse
import csv
import os
import statistics
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

if __package__:
    from . import low_bridge_retry as retry, low_expression_coverage as coverage
else:
    import low_bridge_retry as retry
    import low_expression_coverage as coverage

exact, panel = retry.exact, retry.panel
COVERAGE = Path("docs/evidence/v3_low_expression_coverage.tsv")
SCREEN_SHA = "2bf272699807f03992f7620b326f6c45350cc4678bfce30ea77cc4637676ca81"
DETAIL_SHA = "3598cc6427ad420846f393963d0e49de1bff689f2b704688a65c6ea0efd56c80"
METRICS = ("match90", "match95", "low90", "low95")
FIRST = ("sample base_sha256 candidate_sha256 base_k k outputs match90 match95 low90 "
         "union90 union_low90 gained_screen lost_low_edges")
DETAIL = ("sample target change bin alignment twice unique unique2 unique90 both90 exact bridge "
          "base90 short90 base95 short95 base_hit short_hit")
SETTINGS = dict(min_len="150", genetic_code="1", orf_starts="atg", high_depth_mode="auto",
                keep_short_fragments="false", prune_shallow_fragments="false",
                fragment_storage_mode="auto")


def shorter(k):
    if not 15 < k <= 31 or k % 2 == 0:
        raise ValueError("no supported reduction for this auto k")
    return max(15, k - 4)


def assemble(binary, tmp, files, tag, k):
    fa, report = tmp / (tag + ".fa"), tmp / (tag + ".report")
    command = [binary, "assemble", "-1", files[0].resolve(), "-2", files[1].resolve(),
               "-t", "4", "-o", fa, "--report", report, "--scratch-dir", tmp]
    if tag == "candidate":
        command.extend(("-k", str(k)))
    usage = panel.timed(command)
    with report.open() as f:
        data = dict(csv.reader(f, delimiter="\t"))
    return data, usage


def benchmark(binary, tmp, files, row, offset, auto):
    n = 4 if row["sample"] in retry.REPEAT else 1
    stats = dict(repeats=n, first=retry.order(offset, 0)[0])
    times = defaultdict(list)
    stable = {}
    reports = {}
    for i in range(-1, n):
        for tag in retry.order(offset, i):
            k = auto if tag == "base" else shorter(auto)
            data, usage = assemble(binary, tmp, files, tag, k)
            fasta = tmp / (tag + ".fa")
            expected = row if tag == "base" else dict(row, sha256=panel.digest(fasta),
                                                      outputs=data["output_records"],
                                                      appended=data["orf_branch_paths"])
            sha = exact.check_release(fasta, data, expected)
            storage = "disk" if int(data["fragment_scratch_bytes"]) else "memory"
            if (int(data["k"]) != k or int(data["syncmer_s"]) != k-8 or data["fragment_storage"] != storage
                    or any(data[key] != v for key, v in SETTINGS.items())):
                raise ValueError("unexpected effective settings")
            snapshot = sha, {key: v for key, v in data.items() if not key.endswith("_ms")}
            if stable.setdefault(tag, snapshot) != snapshot:
                raise ValueError(f"unstable {tag} FASTA or report")
            reports[tag] = data
            if i >= 0:
                times[tag].append(usage)
    for key in ("input_bases", "mate_overlap", "merged_pairs", "correction", "corrected_bases",
                "corrected_reads", "adapter_clipped_pairs", "adapter_clipped_bases"):
        if reports["base"][key] != reports["candidate"][key]:
            raise ValueError(f"preprocessing differs at {key}")
        stats[key] = reports["base"][key]
    for tag in retry.MODES:
        stats[tag + "_sha256"] = stable[tag][0]
        for name, series in zip(("wall_s", "cpu_s", "rss_mib"), zip(*times[tag]), strict=True):
            key = f"{tag}_{name}"
            stats[key] = round(statistics.median(series), 6)
            stats[key + "_runs"] = ",".join(f"{v:.6f}" for v in series)
    return stats, reports


def sequences(fasta, data):
    records = {}
    for i, (q, _, seq) in enumerate(panel.read_fasta(fasta), 1):
        if not seq or q != f"tx{i}":
            raise ValueError("invalid FASTA sequence or ID")
        records[q] = min(seq, exact.stages.reverse(seq))
    if (len(records), sum(map(len, records.values()))) != (
            int(data["output_records"]), int(data["output_bases"])):
        raise ValueError("output size mismatch")
    return records


def graphs(paf, eligible, low, records):
    result = {key: defaultdict(set) for key in METRICS}
    for h in panel.parse_paf(paf):
        q, t = h["query"], h["target"]
        if len(records[q]) != h["qlen"]:
            raise ValueError("query length mismatch")
        if t not in eligible or h["identity"] < .95 or h["block"] < 100:
            continue
        for cutoff in (90, 95):
            if (100*(h["qend"]-h["qstart"]) >= cutoff*h["qlen"]
                    and 100*(h["tend"]-h["tstart"]) >= cutoff*h["tlen"]):
                result[f"match{cutoff}"][q].add(t)
                if t in low:
                    result[f"low{cutoff}"][q].add(t)
    return result


def targets(graph):
    return {t for group in graph.values() for t in group}


def compare(key, left, right, sequences_by_arm):
    # Keep the two query namespaces separate even if names or sequences coincide.
    pool, collapsed = {}, defaultdict(set)
    for arm, graph in enumerate((left, right)):
        for q, ids in graph.items():
            pool[arm, q] = ids
            collapsed[sequences_by_arm[arm][q]].update(ids)
    old, new = targets(left), targets(right)
    before, after, union, unique = map(panel.matching_size, (left, right, pool, collapsed))
    if not (max(before, after) <= union <= min(before + after, len(old | new)) and unique <= union):
        raise ValueError("invalid pooled matching")
    suffix = key.removeprefix("match") if key.startswith("match") else "_" + key
    return {"base_" + key: before, key: after, "union" + suffix: union, "dedup" + suffix: unique,
            "base_hits" + suffix: len(old), "hits" + suffix: len(new),
            "gained" + suffix: len(new - old), "lost" + suffix: len(old - new)}


def evaluate_arm(tmp, tag, report, index, genes, eligible, low):
    fa, paf = tmp / (tag + ".fa"), tmp / (tag + ".paf")
    records = sequences(fa, report)
    exact.align(index, fa, paf)
    graphs_by_key = graphs(paf, eligible, low, records)
    scores, hits = panel.score(paf, eligible, low)
    warnings, best, assigned = retry.audit_hits(paf, genes, eligible, low, set(), low, scores["low90"])
    if (any(targets(graphs_by_key[k]) != hits[k] or panel.matching_size(graphs_by_key[k]) != n
            for k, n in scores.items()) or assigned.keys() != hits["low90"]
            or warnings["base_q90"] != len(hits["query90"])):
        raise ValueError("inconsistent alignment audit")
    n = len(records)
    stats = dict(outputs=n, duplicates=n-len(set(records.values())))
    for key in ("k", "syncmer_s", "min_len", "orf_branch_paths", "output_bases", "graph_nodes",
                "observed_edges", "unitigs", "deep_support", "high_depth_incomplete_records",
                "fragment_storage", "fragment_scratch_bytes"):
        stats[key] = report[key]
    for key, value in warnings.items():
        if key.startswith("base_"):
            stats[key[5:]] = value
    for cutoff in (90, 95):
        m = scores[f"match{cutoff}"]
        stats[f"precision{cutoff}"] = round(m/n, 9)
        stats[f"f1_{cutoff}"] = round(2*m/(n+len(eligible)), 9)
    return stats, records, graphs_by_key, assigned, best


def cohorts(rows, low, positive, frozen, bridges):
    """Keep the baseline k, evidence, transition bin and hit stratum fixed."""
    seen, edges, result = set(), set(), {}
    for r in rows:
        t = r["target"]
        if t in seen or str(r["k"]) != frozen["k"] or r["sample"] != frozen["sample"]:
            raise ValueError("duplicate target or wrong library/k")
        seen.add(t)
        if int(r["edge"]):
            edges.add(t)
            continue
        length = int(r["length"])
        if 10*int(r["covered"]) < 9*length:
            continue
        result[t] = dict(bin=r["bin"], alignment=r["alignment"],
                         twice=int(10*int(r["replicated"]) >= 9*length),
                         unique=int(int(r["specific"]) > 0), unique2=int(int(r["both"]) > 0),
                         unique90=int(10*int(r["specific"]) >= 9*length),
                         both90=int(10*int(r["both"]) >= 9*length),
                         exact=int(r["stage"] in exact.stages.GATES), bridge=int(t in bridges))
    if seen != low or edges != positive or not bridges.keys() <= result.keys():
        raise ValueError("changed baseline low IDs or edges")
    controls = dict(raw_neg=len(result), positive=len(edges), negative=len(seen)-len(edges))
    for b in coverage.BINS:
        controls[b + "_neg"] = sum(r["bin"] == b for r in result.values())
    for key in ("ref_only", "query_only", "partial", "none"):
        controls[key] = sum(r["alignment"] == key for r in result.values())
    for key, flag in zip(("twice", "any_unique", "any_unique2", "unique", "unique2", "exact"),
                         ("twice", "unique", "unique2", "unique90", "both90", "exact"), strict=True):
        controls[key + "_neg"] = sum(r[flag] for r in result.values())
    if any(int(frozen[k]) != v for k, v in controls.items()):
        raise ValueError("screen differs from coverage table")
    return result


def changes(sample, screen, assigned, strict, best):
    def hit(hits, t):
        if (t, "*") not in hits:
            return "."
        _, tc, qc, q = hits[t, "*"]
        return f"{q}:{qc:.6f}:{tc:.6f}"

    old, new = assigned
    if screen.keys() & old.keys():
        raise ValueError("screen must exclude competition")
    gained, lost = new.keys()-old.keys(), old.keys()-new.keys()
    before, after = ({t for t, label in arm.items() if label == "matched"} for arm in assigned)
    stats = dict(lost_low_edges=len(lost), screen=len(screen), gained_screen=len(gained & screen.keys()),
                 matched_screen=sum(new.get(t) == "matched" for t in screen),
                 strict_screen=len(screen.keys() & strict[1]),
                 gained_assigned=len(after-before), lost_assigned=len(before-after))
    for key in (*coverage.BINS, "ref_only", "query_only", "partial", "none", "twice", "unique",
                "unique2", "unique90", "both90", "exact", "bridge"):
        ids = {t for t, r in screen.items() if r["bin"] == key or r["alignment"] == key or r.get(key)}
        stats["screen_" + key] = len(ids)
        stats["gained_" + key] = len(ids & gained)
    rows = []
    for t in sorted(screen.keys() | old.keys() | new.keys()):
        change = "gain" if t in gained else "loss" if t in lost else "held" if t in old else "miss"
        rows.append(dict(sample=sample, target=t, change=change, **screen.get(t, {}),
                         base90=old.get(t, "."), short90=new.get(t, "."),
                         base95=int(t in strict[0]), short95=int(t in strict[1]),
                         base_hit=hit(best[0], t), short_hit=hit(best[1], t)))
    return stats, rows


def evaluate(binary, tmp, row, files, offset, catalog, frozen, rows, bridges):
    if panel.digest(*files) != row["inputs_sha256"] or frozen["base_sha256"] != row["sha256"]:
        raise ValueError("input or baseline mismatch")
    eligible, low = panel.expression_groups(files[2])
    if (len(eligible), len(low)) != (int(row["eligible"]), int(row["low_eligible"])):
        raise ValueError("expression groups differ")
    stats = dict(sample=row["sample"], species=frozen["species"], pairs=row["pairs"],
                 eligible=len(eligible), low=len(low))
    timing, reports = benchmark(binary, tmp, files, row, offset, int(frozen["k"]))
    seqs, graphs_by_arm, assigned, best = [], [], [], []
    for tag in retry.MODES:
        scores, records, graph, labels, hits = evaluate_arm(tmp, tag, reports[tag], *catalog, eligible, low)
        stats.update({("base_" if tag == "base" else "") + k: v for k, v in scores.items()})
        seqs.append(records)
        graphs_by_arm.append(graph)
        assigned.append(labels)
        best.append(hits)
    stats["shared_sequences"] = len(set(seqs[0].values()) & set(seqs[1].values()))
    for key in METRICS:
        stats.update(compare(key, graphs_by_arm[0][key], graphs_by_arm[1][key], seqs))
        if key in row and stats["base_" + key] != int(row[key]):
            raise ValueError(f"different frozen {key}")
    screen = cohorts(rows, low, set(assigned[0]), frozen, bridges)
    if {r["target"]: r["assignment"] for r in rows if int(r["edge"])} != assigned[0]:
        raise ValueError("baseline low assignment changed")
    outcomes, detail = changes(row["sample"], screen, assigned,
                               [targets(g["low95"]) for g in graphs_by_arm], best)
    stats.update(outcomes, **timing)
    return stats, detail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=dict(panel.libraries()))
    parser.add_argument("--coverage", type=Path, help="reuse the complete frozen coverage --targets listing")
    parser.add_argument("--targets", type=Path, help="write changes in low90 edge membership")
    parser.add_argument("--details", type=Path, help="write all screen IDs and either arm's low90 hits")
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.coverage, args.targets, args.details) if p]
    if len(set(paths)) != len(paths):
        parser.error("use separate files")
    baseline, inputs = exact.frozen()
    if panel.digest(COVERAGE) != SCREEN_SHA:
        raise ValueError("coverage table changed")
    with COVERAGE.open() as f:
        frozen = {r["sample"]: r for r in csv.DictReader(f, delimiter="\t")}
    cached = defaultdict(list)
    if args.coverage:
        if panel.digest(args.coverage) != DETAIL_SHA:
            raise ValueError("expected the original full-panel coverage --targets output")
        with args.coverage.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cached[r["sample"]].append(r)
        if cached.keys() != frozen.keys() or sum(map(len, cached.values())) != 62454:
            raise ValueError("use complete coverage listing")
    bridges = retry.load_targets(None)
    results, listing, indexes = [], [], {}
    with tempfile.TemporaryDirectory(prefix="mintx-k-") as directory:
        root = Path(directory).resolve()
        if args.coverage:
            exact.run("cargo", "build", "--release", "--locked", "--offline", "-j4", "--bin", "mintx",
                      env=dict(os.environ, CARGO_TARGET_DIR=str(root / "target")))
        else:
            exact.build(root)
        binary = root / "target/release/mintx"
        print("release", panel.digest(binary), file=sys.stderr)
        for i, row in enumerate(baseline):
            sample, species = row["sample"], row["species"]
            if args.sample and sample != args.sample:
                continue
            print(sample, file=sys.stderr, flush=True)
            files = inputs[sample]
            if args.coverage:
                rows = cached.pop(sample)
            else:
                with tempfile.TemporaryDirectory(dir=root) as tmp:
                    summary, rows = coverage.diagnose(root, Path(tmp), row, files)
                    if {k: str(v) for k, v in summary.items()} != frozen[sample]:
                        raise ValueError("regenerated coverage differs")
            if species not in indexes:
                index = root / (species.split()[0] + ".mmi")
                if not index.exists():
                    exact.run(panel.MM2, "-t", "4", "-x", "asm5", "-d", index, panel.REFS[species])
                indexes[species] = index, retry.read_reference_transcripts(panel.REFS[species])[1]
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                stats, detail = evaluate(binary, Path(tmp), row, files, i, indexes[species],
                                         frozen[sample], rows, bridges[sample])
                results.append(stats)
                listing.extend(detail)
                print(sample, stats["match90"], stats["low90"], stats["gained_screen"],
                      file=sys.stderr, flush=True)
    if not args.sample and tuple(sum(r[k] for r in results) for k in
                                 ("low", "base_low90", "base_outputs", "base_hits_low90", "screen",
                                  "screen_unique2", "screen_exact", "screen_bridge")) != (
                                      62454, 233, 233492, 236, 1083, 183, 27, 52):
        raise ValueError("baseline totals differ")
    for path in (args.targets, args.details):
        if path:
            with path.open("w") as f:
                exact.write(f, (r for r in listing if path == args.details or r["change"] in ("gain", "loss")),
                            DETAIL)
    exact.write(sys.stdout, results, FIRST + " " + " ".join(k for k in results[0] if k not in FIRST.split()))


if __name__ == "__main__":
    main()
