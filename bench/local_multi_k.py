"""Serial baseline plus matched local rescue with native and shorter graphs."""
import argparse
from collections import Counter, defaultdict
import csv
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile

if __package__:
    from . import low_expression_short_k as prior
else:
    import low_expression_short_k as prior

exact, retry, panel = prior.exact, prior.retry, prior.panel
MODES = ("native", "short")
REPEAT = {"SRR15294172", "SRR27930027"}
TABLE = Path("docs/evidence/v3_low_expression_short_k.tsv")
CHANGES = TABLE.with_name(TABLE.stem + "_targets.tsv")
STATUS = ("crowded competing absent disconnected cycle complex multiple overlap discordant "
          "unsupported duplicate one kept").split()
DETAIL = "sample mode target prior_gain parents links both both_tried attempts walks kept one edge matched edge1"


def build(root, tests=False):
    source = root / "source"
    example = source / "examples/local_multi_k"
    example.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copyfile(name, source / name)
    for folder in ("src", "crates"):
        shutil.copytree(folder, source / folder)
    for suffix in ("", "_reads", "_graph"):
        name = f"local_multi_k{suffix}.rs"
        shutil.copyfile(Path("bench") / name, example / (name if suffix else "main.rs"))
    target = root / "target"
    flags = ["--locked", "--offline", "-j4", "--example", "local_multi_k"]
    command = ["test"] if tests else ["build", "--release", "--bin", "mintx"]
    subprocess.run(["cargo", *command, *flags], cwd=source, check=True, stdout=sys.stderr,
                   env=dict(os.environ, CARGO_TARGET_DIR=str(target)))
    return target / "release/mintx", target / "release/examples/local_multi_k"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def cohorts(cache):
    if (panel.digest(TABLE) != "d86757fe41046c12df6a03087ea451163a60fac3d164c56cb26e63f674f02140"
            or panel.digest(CHANGES) != "19c9a3f8bac249ab4e40fad0ecfce5f02ed148a052e741f80dea1087f10b5699"):
        raise ValueError("changed trial data")
    saved = {r["sample"]: r for r in rows(TABLE)}
    gains, screens = defaultdict(set), defaultdict(set)
    for r in rows(CHANGES):
        if r["change"] == "gain":
            gains[r["sample"]].add(r["target"])
    if cache:
        if panel.digest(cache) != prior.DETAIL_SHA:
            raise ValueError("use frozen full coverage --targets TSV")
        for r in rows(cache):
            if r["edge"] == "0" and 10*int(r["covered"]) >= 9*int(r["length"]):
                screens[r["sample"]].add(r["target"])
    return saved, gains, screens


def raw_screen(root, tmp, files, row, k, low, positives):
    scanner = root / "raw"
    if not scanner.exists():
        exact.run("rustc", "--edition=2021", "-O", "bench/low_expression_attrition.rs", "-o", scanner)
    seq = {t: s for t, _, s in panel.read_fasta(panel.REFS[row["species"]])}
    catalog, targets = tmp / "catalog", tmp / "low"
    catalog.write_text("".join(s+"\n" for s in seq.values()))
    targets.write_text("".join(f"{t}\t{seq[t]}\n" for t in sorted(low)))
    exact.run(scanner, str(k), row["pairs"], *files[:2], targets, catalog, "--coverage",
              output=tmp / "raw.tsv")
    listing = rows(tmp / "raw.tsv")
    if len(listing) != len(low) or {r["target"] for r in listing} != low:
        raise ValueError("incomplete raw scan")
    return {r["target"] for r in listing if 10*int(r["covered"]) >= 9*int(r["length"])} - positives


def timing(measures, prefix):
    out = {}
    for label, series in zip(("wall_s", "cpu_s", "rss_mib", "scan_s"), zip(*measures)):
        out[prefix+label] = round(statistics.median(series), 5)
        out[prefix+label+"_runs"] = ",".join(f"{x:.5f}" for x in series)
    return out


def prefix(old, new):
    if not new.read_bytes().startswith(old.read_bytes()):
        raise ValueError(f"changed prefix of {old.name}")


def benchmark(bins, tmp, row, files, offset, auto):
    assembly, rescue = bins
    n = 4 if row["sample"] in REPEAT else 1
    times, stable = defaultdict(list), {}
    base = tmp / "base.fa"
    for i in range(-1, n):
        data, usage = prior.assemble(assembly, tmp, files, "base", auto)
        sha = exact.check_release(base, data, row)
        if (int(data["k"]) != auto or int(data["syncmer_s"]) != auto-8
                or any(data[k] != v for k, v in prior.SETTINGS.items())):
            raise ValueError("unexpected base settings")
        fields = {k: v for k, v in data.items() if not k.endswith("_ms")}
        if stable.setdefault("base", fields) != fields:
            raise ValueError("unstable assembly")
        if i >= 0:
            times["base"].append(usage)
        for mode in (MODES[::-1] if (i+offset) % 2 else MODES):
            k = auto if mode == "native" else auto-4
            dest = tmp / mode
            if dest.exists():
                shutil.rmtree(dest)
            usage = panel.timed([rescue, str(k), base, *files[:2], dest])
            prefix(base, dest / "combined.fa")
            hashes = tuple(panel.digest(dest / f) for f in ("combined.fa", "single.fa", "counts", "trace"))
            if stable.setdefault(mode, hashes) != hashes:
                raise ValueError(f"unstable {mode} sequence or trace")
            if i >= 0:
                times[mode].append((*usage, int((dest / "scan_us").read_text())/1e6))
    if panel.digest(base) != sha:
        raise ValueError("modified base")
    common = dict(repeats=n, first=MODES[offset % 2], **timing(times["base"], "base_"))
    return data, {m: dict(common, **timing(times[m], "")) for m in MODES}


def trace(dest, base, k, pairs):
    with (dest / "counts").open() as f:
        counts = {key: int(v) for key, v in csv.reader(f, delimiter="\t")}
    paths = {}
    for r in rows(dest / "trace"):
        key = int(r["a"]), int(r["b"])
        a, b = key
        s = r.pop("status")
        v = {name: int(x) for name, x in r.items()}
        if (key in paths or not 0 <= a//2 < b//2 < len(base) or s not in STATUS
                or not 0 <= v["support"] <= v["exact"] <= v["votes"] or v["votes"] == 0
                or (s == "one" and v["support"] != 1) or (s == "kept" and v["support"] < 2)
                or bool(v["tx"]) != (s in ("kept", "one"))
                or bool(v["support"]) != (s in ("kept", "one", "duplicate"))
                or not 0 <= v["local"] <= 512 or bool(v["local"]) != (s not in STATUS[:2])):
            raise ValueError("invalid link")
        paths[key] = dict(status=s, **v)
    counts["votes"] = sum(t["votes"] for t in paths.values())
    if (counts.pop("scanned") != pairs or counts.pop("k") != k or counts["links"] != len(paths)
            or counts["votes"]+counts["same"]+counts["far"] != counts["two"]
            or not counts["two"] <= counts["recruited"] <= pairs
            or not counts["seeded"] <= counts["ends"] <= len(base)*2):
        raise ValueError("invalid recruitment")
    freq = Counter(t["status"] for t in paths.values())
    counts.update({s: freq[s] for s in STATUS})
    counts.update(attempts=sum(bool(t["local"]) for t in paths.values()),
                  walks=sum(freq[s] for s in STATUS[-4:]),
                  multi=sum(t["votes"] >= 2 and bool(t["local"]) for t in paths.values()),
                  exact=sum(t["exact"] for t in paths.values()), distinct=sum(t["support"] for t in paths.values()),
                  gaps=sum(t["gap"] > 0 and t["status"] == "kept" for t in paths.values()))
    return counts, paths


def canonical(seq):
    return min(seq, exact.stages.reverse(seq))


def additions(dest, base, paths):
    seen = {canonical(s) for s in base}
    if len(seen) != len(base):
        raise ValueError("base duplicates")
    added, single, spans = {}, {}, {}
    for filename, label, records in [("combined.fa", "kept", added), ("single.fa", "one", single)]:
        expected = {t["tx"]: t for t in paths.values() if t["status"] == label}
        for q, _, seq in panel.read_fasta(dest / filename):
            if label == "kept" and int(q[2:]) <= len(base):
                continue  # separately byte-checked
            n = len(base)+len(added)+len(single)+1
            if q != f"tx{n}" or n not in expected or canonical(seq) in seen:
                raise ValueError("record order, duplicate or missing trace")
            t = expected.pop(n)
            def flank(end):
                s = base[end//2]
                return exact.stages.reverse(s) if end % 2 else s
            a, b = flank(t["a"]), flank(t["b"] ^ 1)
            gap = len(seq)-len(a)-len(b)
            if (not seq.startswith(a) or not seq.endswith(b) or not -32 <= gap <= 200
                    or gap != t["gap"] or set(seq)-set("ACGT")):
                raise ValueError("invalid reconstruction")
            seen.add(canonical(seq))
            records[q] = seq
            spans[q] = sorted((len(a), len(a)+gap))
        if expected:
            raise ValueError("missing additions")
    return added, single, spans


def score(paf, eligible, low, seqs):
    graph = prior.graphs(paf, eligible, low, seqs)
    scores, hits = panel.score(paf, eligible, low)
    for key, g in graph.items():
        n = panel.matching_size(g)
        if key in scores and (scores[key] != n or hits[key] != prior.targets(g)):
            raise ValueError("graph score disagreement")
        scores[key] = n
    return scores, graph


def gains(old, new):
    out = {}
    for key, graph in old.items():
        if any(new[key].get(q) != ts for q, ts in graph.items()):
            raise ValueError("original edge changed")
        out["gain_"+key] = len(prior.targets(new[key])-prior.targets(graph))
    return out


def quality(paf, records, spans):
    spanning = set()
    for h in panel.parse_paf(paf):
        q = h["query"]
        if q in records and h["identity"] >= .95 and h["block"] >= 100:
            a, b = spans[q]
            if (h["qstart"] <= a-28 and h["qend"] >= b+28
                    and 10*(h["qend"]-h["qstart"]) >= 9*h["qlen"]):
                spanning.add(q)
    return len(spanning)


def follow(sample, mode, screen, previous, parents, paths, labels, relaxed):
    by_tx = defaultdict(set)
    for key in paths:
        for end in key:
            by_tx[f"tx{end//2+1}"].add(key)
    for t in sorted(screen):
        group = parents[t]
        keys = {key for q in group for key in by_tx[q]}
        freq = Counter(paths[p]["status"] for p in keys)
        both = [p for p in keys if all(f"tx{v//2+1}" in group for v in p)]
        yield dict(sample=sample, mode=mode, target=t, prior_gain=int(t in previous), parents=len(group),
                   links=len(keys), both=len(both), both_tried=sum(bool(paths[p]["local"]) for p in both),
                   attempts=len(keys)-freq["competing"]-freq["crowded"],
                   walks=sum(freq[k] for k in STATUS[-4:]), kept=freq["kept"], one=freq["one"],
                   edge=int(t in labels), matched=int(labels.get(t) == "matched"), edge1=int(t in relaxed))


def differences(arms):
    a, b = arms
    def recruitment(paths):
        return {key: (t["votes"], t["local"]) for key, t in paths.items()}
    if recruitment(a) != recruitment(b):
        raise ValueError("different recruitment")
    for x, y in ((a, b), (b, a)):
        only = Counter(y[k]["status"] for k,t in x.items()
                       if t["status"] in STATUS[-4:] and y[k]["status"] not in STATUS[-4:])
        yield dict(other=",".join(f"{s}={n}" for s,n in sorted(only.items())) or ".",
                   only_walk=sum(t["status"] in STATUS[-4:] and y[k]["status"] not in STATUS[-4:]
                                 for k, t in x.items()),
                   only_kept=sum(t["status"] == "kept" and y[k]["status"] != "kept"
                                 for k, t in x.items()))


def evaluate(root, tmp, bins, row, files, saved, offset, catalog, screen, previous):
    sample, auto = row["sample"], int(saved["base_k"])
    index, genes = catalog
    eligible, low = panel.expression_groups(files[2])
    if (panel.digest(*files) != row["inputs_sha256"] or saved["base_sha256"] != row["sha256"]
            or (len(eligible), len(low)) != (int(row["eligible"]), int(row["low_eligible"]))):
        raise ValueError("baseline inputs changed")
    data, times = benchmark(bins, tmp, row, files, offset, auto)
    fasta, paf = tmp / "base.fa", tmp / "base.paf"
    exact.align(index, fasta, paf)
    base = {q: s for q, _, s in panel.read_fasta(fasta)}
    if (list(base) != [f"tx{i+1}" for i in range(int(row["outputs"]))]
            or sum(map(len, base.values())) != int(data["output_bases"])):
        raise ValueError("changed base records")
    scores, old = score(paf, eligible, low, base)
    for key, n in scores.items():
        if n != int(saved["base_"+key]) or (key in row and n != int(row[key])):
            raise ValueError("frozen score mismatch")
    positives = prior.targets(old["low90"])
    if screen is None:
        screen = raw_screen(root, tmp, files, row, auto, low, positives)
    if (not previous <= screen <= low - positives or len(previous) != int(saved["gained_screen"])
            or len(screen) != int(saved["screen"]) or len(positives) != int(saved["base_hits_low90"])):
        raise ValueError("screen or previous gains changed")
    parents = defaultdict(set)
    for h in panel.parse_paf(paf):
        if h["target"] in screen and h["block"] >= 100 and h["identity"] >= .95:
            parents[h["target"]].add(h["query"])
    results, details, arms, sequences, additions90 = [], [], [], [], []
    controls = [dict(target=t, edge=True) for t in sorted(positives)]
    exact.stages.assign_edges(controls, old["low90"], scores["low90"])
    for mode in MODES:
        dest = tmp / mode
        k = auto if mode == "native" else auto-4
        counts, paths = trace(dest, base, k, int(row["pairs"]))
        arms.append(paths)
        extra, one, spans = additions(dest, list(base.values()), paths)
        sequences.append({canonical(s) for s in extra.values()})
        combined, mapped = dest / "combined.fa", dest / "combined.paf"
        exact.align(index, combined, mapped)
        prefix(paf, mapped)
        new, graph = score(mapped, eligible, low, base | extra)
        delta = gains(old, graph)
        additions90.append({canonical(s): graph["match90"].get(q, set()) for q, s in extra.items()})
        risk, _, labels = retry.audit_hits(mapped, genes, eligible, low, extra, (), new["low90"])
        if (any(int(saved[key]) != v for key, v in risk.items() if key.startswith("base_"))
                or labels.keys() != prior.targets(graph["low90"])):
            raise ValueError("changed base quality or inconsistent assignment")
        risk["low_reassigned"] = sum(labels[t["target"]] != t["assignment"] for t in controls)
        for cutoff in (90, 95):
            m = new[f"match{cutoff}"]
            n = len(base)+len(extra)
            risk[f"precision{cutoff}"] = round(m/n, 9)
            risk[f"f1_{cutoff}"] = round(2*m/(n+len(eligible)), 9)
        # Relaxed policy adds exactly the single-coordinate extras.
        relaxed = graph
        single_risk = {key: 0 for key in ("q90", "split", "split5", "conflict", "expressed")}
        if one:
            alt = dest / "single.paf"
            exact.align(index, dest / "single.fa", alt)
            singles = prior.graphs(alt, eligible, low, one)
            relaxed = {key: g | singles[key] for key, g in graph.items()}
            warnings, _, _ = retry.audit_hits(alt, genes, eligible, low, one, (),
                                              panel.matching_size(singles["low90"]))
            single_risk = {key: warnings["added_"+key] for key in single_risk}
        weak = {"pe1_"+key: panel.matching_size(g) for key, g in relaxed.items()}
        weak.update({"one_"+key: value for key, value in single_risk.items()})
        baseline_ids = prior.targets(old["match90"])
        weak["old_only"] = sum(ts <= baseline_ids
                               for q, ts in graph["match90"].items() if q in extra)
        relaxed_ids = prior.targets(relaxed["low90"])
        audit = list(follow(sample, mode, screen, previous, parents, paths, labels, relaxed_ids))
        details.extend(audit)
        for key in ("parents", "links", "both", "both_tried", "attempts", "walks", "kept", "one", "edge", "matched", "edge1"):
            weak["screen_"+key] = sum(bool(r[key]) for r in audit)
        if any(scores[key] > new[key] or new[key] > weak["pe1_"+key] for key in scores):
            raise ValueError("nonmonotone matching")
        stats = dict(sample=sample, mode=mode, base_k=auto, k=k, base_sha256=row["sha256"],
                     candidate_sha256=panel.digest(combined), added=counts.pop("kept"),
                     outputs=len(base)+len(extra), **new, species=saved["species"], pairs=row["pairs"],
                     eligible=len(eligible), low=len(low), base_outputs=len(base), base_bases=data["output_bases"],
                     added_bases=sum(map(len, extra.values())), duplicates=0,
                     **{"base_"+key: v for key, v in scores.items()}, **delta, **counts,
                     **risk, span=quality(mapped, extra, spans), screen=len(screen), prior=len(previous),
                     recovered=len(previous & labels.keys()), recovered1=len(previous & relaxed_ids),
                     **weak, **times[mode])
        results.append(stats)
        print(sample, mode, counts["attempts"], counts["walks"], len(extra), len(one), new,
              file=sys.stderr, flush=True)
    if any(results[0][k] != results[1][k] for k in
           ("ends", "seeded", "recruited", "two", "far", "same", "votes", "links", "crowded", "competing")):
        raise ValueError("recruitment differs")
    shared = sequences[0] & sequences[1]
    for i, (stats, diff) in enumerate(zip(results, differences(arms), strict=True)):
        common = {("shared", s): additions90[i][s] for s in shared}
        stats.update(diff, shared=len(shared), shared90=panel.matching_size(old["match90"] | common),
                     only_hits=len(prior.targets(additions90[i]) - prior.targets(additions90[1-i])
                                   - prior.targets(old["match90"])))
    return results, details


def run(root, bins, args):
    baseline, inputs = exact.frozen()
    saved, gains18, screens = cohorts(args.coverage)
    print("release and local", *map(panel.digest, bins), file=sys.stderr)
    indexes, result, details = {}, [], []
    for i, row in enumerate(baseline):
        name, species = row["sample"], row["species"]
        if args.sample and name != args.sample:
            continue
        print(name, file=sys.stderr, flush=True)
        if species not in indexes:
            idx = root / (species.split()[0]+".mmi")
            exact.run(panel.MM2, "-t", "4", "-x", "asm5", "-d", idx, panel.REFS[species])
            indexes[species] = idx, retry.read_reference_transcripts(panel.REFS[species])[1]
        with tempfile.TemporaryDirectory(dir=root) as work:
            stats, audit = evaluate(root, Path(work), bins, row, inputs[name], saved[name], i,
                                    indexes[species], screens[name] if args.coverage else None, gains18[name])
            result.extend(stats)
            details.extend(audit)
    for mode in MODES:
        group = [r for r in result if r["mode"] == mode]
        if not args.sample and tuple(sum(r[k] for r in group) for k in
                ("low", "base_low90", "base_outputs", "base_match90", "screen", "prior")) != (
                    62454, 233, 233492, 11116, 1083, 18):
            raise ValueError("incomplete panel")
    for dest, records in [(args.targets, (r for r in details if r["prior_gain"])), (args.details, details)]:
        if dest:
            with dest.open("x") as out:
                exact.write(out, records, DETAIL)
    exact.write(sys.stdout, result, " ".join(result[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=dict(panel.libraries()))
    parser.add_argument("--coverage", type=Path, help="optional frozen complete coverage --targets listing")
    parser.add_argument("--targets", type=Path, help="new TSV for 18 earlier gains")
    parser.add_argument("--details", type=Path, help="new TSV for all 1083 screened misses")
    parser.add_argument("--rust-tests", action="store_true")
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.targets, args.details) if p]
    if len(set(paths)) != len(paths) or any(p.exists() for p in paths):
        parser.error("choose distinct new output paths")
    with tempfile.TemporaryDirectory(prefix="mintx-local-") as directory:
        root = Path(directory).resolve()
        bins = build(root, args.rust_tests)
        if not args.rust_tests:
            run(root, bins, args)


if __name__ == "__main__":
    main()
