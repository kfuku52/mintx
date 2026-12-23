"""Audit broken raw coverage, observed graph transitions and emitted hits on the v3 panel."""

import argparse
import csv
from collections import defaultdict
from io import StringIO
from pathlib import Path
import sys
import tempfile

if __package__:
    from . import low_expression_attrition as exact
else:
    import low_expression_attrition as exact

SNAPS = ("built", "fraction", "simplified")
BINS = ("unknown", "sparse", "broken", "ratio", "later", "intact")
FIELDS = ("sample target length k edge assignment stage raw covered replicated specific both holes max_gap "
          "bin transitions " + " ".join(f"{s}_{v}" for s in SNAPS
                                        for v in ("hits", "bases", "chain", "runs", "mask")) +
          " seeds weak touch nearby cuts links link2 unused2 alignment record")


def passes(r, field="covered", pct=90):
    return 100 * r[field] >= pct * r["length"]


def measure(coords, mask, k, length):
    """Score union and longest connected chain of complete transition spans."""
    if (len(mask) != max(0, len(coords) - 1) or set(mask) - set("10x")
            or (coords and (coords[0] < 0 or coords[-1] + k > length))):
        raise ValueError("invalid transition grid")
    hits = runs = bases = chain = end = 0
    start = None
    for a, b, flag in zip(coords, coords[1:], mask):
        if b <= a or (b - a > 8) != (flag == "x"):
            raise ValueError("invalid syncmer spacing")
        if flag != "1":
            start = None
            continue
        if start is None:
            start = a
            runs += 1
        hits += 1
        bases += b + k - max(a, end)
        end = b + k
        chain = max(chain, end - start)
    return dict(hits=hits, bases=bases, chain=chain, runs=runs, mask=mask)


def classify(r):
    if not r["transitions"]:
        return "unknown"
    if not passes(r, "built_bases"):
        return "sparse"
    for snap, loss in zip(SNAPS, ("broken", "ratio", "later")):
        if not passes(r, snap + "_chain"):
            return loss
    return "intact"


def graph_row(r, k, coords, masks, cuts, links):
    previous = None
    for stage, mask in zip(SNAPS, masks, strict=True):
        measures = measure(coords, mask, k, r["length"])
        if previous is not None and any(a != "1" and b == "1" for a, b in zip(previous, mask)):
            raise ValueError("gained transition during pruning")
        r.update({f"{stage}_{key}": n for key, n in measures.items()})
        previous = mask
    r["seeds"] = ",".join(map(str, coords))
    r["transitions"] = len(previous) - previous.count("x")
    r["bin"] = classify(r)
    # Verify the independent pre-pruning nominations against actual deletions.
    dropped = [a for a, x, y in zip(coords, *masks[:2]) if x == "1" and y == "0"]
    weak = [item.split(":") for item in cuts.split(",") if item]
    if dropped != [int(v[0]) for v in weak]:
        raise ValueError("ratio nominations differ from observed deletions")
    r.update(cuts=cuts or ".", weak=len(dropped),
             touch=sum(int(v[4]) for v in weak),
             nearby=sum(bool(v[5]) for v in weak))
    # Every internal break in the final mask must have one translated flank pair.
    found = []
    last = None
    for i, flag in enumerate(previous):
        if flag == "1":
            if last is not None and i > last:
                found.append(coords[last])
            last = i + 1
    if found != [int(v[0]) for v in links]:
        raise ValueError("gap link positions disagree")
    r["links"] = ",".join(":".join(v) for v in links) or "."
    strong = [v for v in links if v[1][:-1] != v[2][:-1] and int(v[3]) >= 2]
    r.update(link2=len(strong), unused2=sum(v[5] == "0" for v in strong))


def graphs(tmp, rows, k):
    watched = {r["target"]: r for r in rows if r["edge"] or passes(r)}
    links = defaultdict(list)
    for line in (tmp / "coverage.links").read_text().splitlines():
        name, *values = line.split()
        links[name].append(values)
    if links.keys() - watched.keys():
        raise ValueError("unexpected gap target")
    snapshots = [(tmp / f"coverage.{s}").read_text().splitlines() for s in SNAPS]
    for (name, r), *lines in zip(watched.items(), *snapshots, strict=True):
        parsed = [line.split("\t") for line in lines]
        if any(fields[0] != name or fields[1] != parsed[0][1] for fields in parsed):
            raise ValueError("transition coordinates changed")
        coords = [int(x) for x in parsed[0][1].split(",") if x]
        graph_row(r, k, coords, [fields[2] for fields in parsed], parsed[0][3], links[name])
    weak, varied, paired = map(int, (tmp / "census").read_text().split())
    report = dict(csv.reader((tmp / "probe.report").read_text().splitlines(), delimiter="\t"))
    if weak != int(report["removed_low_fraction"]) or not 0 <= paired <= varied <= weak:
        raise ValueError("inconsistent graph census")
    return dict(graph_weak=weak, graph_varied=varied, graph_paired=paired)


def alignments(paf, rows):
    """One record per hit. Prefer target-only to query-only if both exist on different hits."""
    by_id = {r["target"]: r for r in rows}
    ranks = {}
    for h in exact.panel.parse_paf(paf):
        name = h["target"]
        if name not in by_id or h["block"] < 100 or h["identity"] < 0.95:
            continue
        r = by_id[name]
        if h["tlen"] != r["length"]:
            raise ValueError("PAF reference length differs")
        q = h["qend"] - h["qstart"]
        t = h["tend"] - h["tstart"]
        qc, tc = q / h["qlen"], t / h["tlen"]
        rank = (tc >= .9, qc >= .9, min(qc, tc), tc, qc, h["identity"])
        if rank > ranks.get(name, ()):
            ranks[name] = rank
            r["record"] = f"{h['query']}:{q}/{h['qlen']}:{t}/{h['tlen']}"
    for name, r in by_id.items():
        tc, qc = ranks.get(name, (False, False))[:2]
        if (tc and qc) != r["edge"]:
            raise ValueError("edge flags disagree with alignments")
        r["alignment"] = ("edge" if r["edge"] else "ref_only" if tc else "query_only" if qc
                          else "partial" if name in ranks else "none")


def summarize(stats, rows):
    pos = [r for r in rows if r["edge"]]
    neg = [r for r in rows if not r["edge"]]
    if (len(rows) != stats["low"] or len({r["target"] for r in rows}) != len(rows)
            or len(pos) != stats["matched"] + stats["competition"]):
        raise ValueError("invalid low cohort")
    out = dict(sample=stats["sample"], low=len(rows), positive=len(pos), negative=len(neg))
    for r in rows:
        if not (0 < r["length"] and 0 <= r["raw"] <= r["covered"] <= r["length"]
                and 0 <= r["both"] <= r["replicated"] <= r["covered"]
                and r["both"] <= r["specific"] <= r["covered"]
                and r["twice"] <= r["replicated"]):
            raise ValueError("invalid union lengths")
        r.update(k=stats["k"], edge=int(r["edge"]))
    for tag, key in (("raw", "covered"), ("twice", "replicated"), ("unique", "specific"),
                     ("unique2", "both")):
        for side, subset in (("pos", pos), ("neg", neg)):
            out[f"{tag}_{side}"] = sum(passes(r, key) for r in subset)
    out.update(species=stats["species"], k=stats["k"])
    for side, subset in (("pos", pos), ("neg", neg)):
        raw = [r for r in subset if passes(r)]
        if any(r["bin"] not in BINS for r in raw):
            raise ValueError("missing graph classification")
        counts = dict(exact=sum(exact.stages.passes(r, "raw") for r in raw),
                      any_unique=sum(r["specific"] > 0 for r in raw),
                      any_unique2=sum(r["both"] > 0 for r in raw),
                      gap0=sum(r["holes"] == 0 for r in raw),
                      gap5=sum(r["max_gap"] <= 5 for r in raw),
                      gapk=sum(r["max_gap"] <= r["k"] for r in raw))
        counts.update({b: sum(r["bin"] == b for r in raw) for b in BINS})
        for stage in SNAPS:
            counts[stage] = sum(passes(r, stage + "_bases") for r in raw)
        for key in ("weak", "touch", "nearby", "link2", "unused2"):
            counts[key] = sum(r[key] > 0 for r in raw)
        out.update({f"{key}_{side}": n for key, n in counts.items()})
        if side == "neg":
            for kind in ("ref_only", "query_only", "partial", "none"):
                out[kind] = sum(r["alignment"] == kind for r in raw)
    return out


def verify_exact(stats, rows):
    """Compare both original outputs, including ordering, formatting and LF."""
    for table, records in (("attrition", [stats]),
                           ("supported", [r for r in rows if r["stage"] in exact.stages.GATES])):
        path = Path(f"docs/evidence/v3_low_expression_{table}.tsv")
        header, *lines = path.read_bytes().splitlines(keepends=True)
        prefix = stats["sample"].encode() + b"\t"
        expected = header + b"".join(line for line in lines if line.startswith(prefix))
        out = StringIO()
        exact.write(out, records, header.decode())
        if out.getvalue().encode() != expected:
            raise ValueError(f"exact {table} differs for {stats['sample']}")


def diagnose(root, tmp, row, files):
    stats, rows = exact.diagnose(root, tmp, row, files, coverage=True)
    verify_exact(stats, rows)
    census = graphs(tmp, rows, stats["k"])
    alignments(tmp / "base.paf", rows)
    result = summarize(stats, rows)
    result.update(census, base_sha256=stats["base_sha256"])
    return result, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=dict(exact.panel.libraries()), help="one library only")
    parser.add_argument("--targets", type=Path, help="write all low IDs with raw and transition data")
    args = parser.parse_args()
    panel, inputs = exact.frozen()
    summary, details = [], []
    with tempfile.TemporaryDirectory(prefix="mintx-coverage-") as work:
        root = Path(work).resolve()
        exact.build(root)
        for row in panel:
            name = row["sample"]
            if args.sample and name != args.sample:
                continue
            print(name, file=sys.stderr, flush=True)
            with tempfile.TemporaryDirectory(dir=root) as scratch:
                stats, rows = diagnose(root, Path(scratch), row, inputs[name])
                summary.append(stats)
                if args.targets:
                    details.extend(rows)
    if not args.sample and tuple(sum(r[f] for r in summary) for f in
                                 ("low", "positive", "exact_pos", "exact_neg")) != (62454, 236, 36, 27):
        raise ValueError("panel controls differ")
    if args.targets:
        with args.targets.open("w") as out:
            exact.write(out, details, FIELDS)
    exact.write(sys.stdout, summary, " ".join(summary[0]))


if __name__ == "__main__":
    main()
