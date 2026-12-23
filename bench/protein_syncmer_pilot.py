"""Run the fixed terminal-overlap pilot on the 15 frozen ORF-both assemblies."""

import argparse
import csv
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

if __package__:
    from . import orf_default_comparison as stage
else:
    import orf_default_comparison as stage


BASE = Path("docs/evidence/v3_orf_default_comparison.tsv")
EVIDENCE = Path("docs/evidence/v3_protein_syncmer_pilot.tsv")
MODES = ("nt", "protein")
SCORES = ("match90", "match95", "low90")
RESOURCES = ("wall_s", "cpu_s", "rss_mib")
REPEATS = 4
FROZEN = {
    BASE: "505831e89353e310ee73c8193a8ca8af28cdd3a935e6efaf581b18d8ac9acc56",
    stage.MM2: "c37b80e3aeb47770d3e83896f8bc5be090610291da337d946f9564f7e4145335",
    stage.REFS["Arabidopsis thaliana"]: "4a4302c4d5320cd8c26437bbb307145de63d749585931a144c40f5ffe47cbfe8",
    stage.REFS["Drosophila melanogaster"]: "9ddb50ca3eb4f8612b4402b7328ab3655ebf68164abb4604d6d00f3e127106d4",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def assemble(tmp, files, info, old):
    fa, report = tmp / "base.fa", tmp / "report"
    subprocess.run([stage.MINTX, "assemble", "-1", files[0], "-2", files[1], "-t", "4",
                    *stage.FLAGS["both"], "-o", fa, "--report", report, "--scratch-dir", tmp],
                   check=True)
    data = dict(csv.reader(report.read_text().splitlines(), delimiter="\t"))
    require(int(data["input_records"]) == 2 * info["pairs"] and data["threads"] == "4"
            and data["engine"] == "v3" and data["organism"] == "eukaryote", "assembly settings")
    require(stage.digest(fa) == old["sha256"] == info["change"]["sha256"]["tx.fa"], "base SHA")
    records = [(name, seq) for name, _, seq in stage.read_fasta(fa)]
    require(len({q for q, _ in records}) == len(records) == old["outputs"] == int(data["output_records"])
            == info["before"]["output_records"] + info["change"]["added"], "base count")
    return fa, records, int(data.get("fragment_scratch_bytes", 0))


def run_pass(command, stats):
    with stats.open("w") as out:
        start = time.perf_counter()
        with subprocess.Popen(command, stdout=out) as child:
            _, status, usage = os.wait4(child.pid, 0)
            wall = time.perf_counter() - start
            child.returncode = os.waitstatus_to_exitcode(status)
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
    rss = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    return wall, usage.ru_utime + usage.ru_stime, rss


def measure(binary, fa, offset):
    results = {}
    runs = defaultdict(list)
    stats = fa.parent / "counts"
    for i in range(-1, REPEATS):
        for mode in (MODES[::-1] if (offset + i) % 2 else MODES):
            extra = fa.with_name(mode + ".fa")
            elapsed = run_pass([binary, mode, fa, extra], stats)
            fields = {k: int(v) for k, v in (p.split("=") for p in stats.read_text().split())}
            row = dict(added_sha256=stage.digest(extra), **fields)
            require(results.setdefault(mode, row) == row, "inconsistent extra FASTA or counts")
            if i >= 0:
                runs[mode].append(elapsed)
    for mode, values in runs.items():
        for key, series in zip(RESOURCES, zip(*values)):
            rounded = [round(value, 6) for value in series]
            results[mode][key] = f"{statistics.median(rounded):.7f}"
            results[mode][key + "_runs"] = ",".join(f"{v:.6f}" for v in rounded)
    return results


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canonical(seq):
    return min(seq, rc(seq))


def inspect(extra, records, stats):
    """Rebuild every emitted sequence independently from its two base records."""
    seen = {canonical(s) for _, s in records}
    ends = set()
    joins = {}
    for q, header, seq in stage.read_fasta(extra):
        match = re.fullmatch(r"pilot_(\d+)_(\d+)_(\d+) mm=(\d+) via=(nt|aa)", header)
        require(match and q not in joins, "bad or duplicate extra ID")
        a, b, n, mm = map(int, match.groups()[:4])
        require(a // 2 < b // 2 < len(records) and 90 <= n <= 180, "parents or overlap")
        require(a not in ends and b ^ 1 not in ends, "reused end")
        ends.update((a, b ^ 1))
        left, right = (rc(records[i // 2][1]) if i % 2 else records[i // 2][1] for i in (a, b))
        require(min(len(left), len(right)) >= n + 45 and seq == left + right[n:], "wrong join")
        require(not set(left + right) - set("ACGT"), "ambiguous parent")
        x, y = left[-n:], right[:n]
        for s in (x, y):
            require(sum(10 * s.count(c) >= n for c in "ACGT") >= 3, "low complexity")
        diffs = [u != v for u, v in zip(x, y)]
        require(sum(diffs) == mm and 100 * mm <= 8 * n and
                max(sum(diffs[:15]), sum(diffs[-15:])) <= 2, "bad nucleotide support")
        key = canonical(seq)
        require(key not in seen, "duplicate sequence")
        seen.add(key)
        joins[q] = dict(key=key, mm=mm, overlap=n, start=len(left) - n, end=len(left),
                        aa=match[5] == "aa", parents=(records[a // 2][0], records[b // 2][0]))
    require(len(joins) == stats["added"] and sum(j["aa"] for j in joins.values()) == stats["aa_added"],
            "emission counts")
    return joins


def align(fasta, paf, index):
    with paf.open("wb") as out:
        if fasta.stat().st_size:
            subprocess.run([stage.MM2, "-t", "4", *stage.REFERENCE_ALIGNMENT_OPTIONS, index, fasta],
                           stdout=out, check=True)


def edges(paf, eligible):
    """Catalogue query coverage and expressed edges using integer cutoffs."""
    q90, bi90, bi95 = (defaultdict(set) for _ in range(3))
    for h in stage.parse_paf(paf):
        if h["block"] < 100 or 100 * h["matches"] < 95 * h["block"]:
            continue
        q, t = h["query"], h["target"]
        qspan = 100 * (h["qend"] - h["qstart"])
        tspan = 100 * (h["tend"] - h["tstart"])
        if qspan >= 90 * h["qlen"]:
            q90[q].add(t)
            if t in eligible and tspan >= 90 * h["tlen"]:
                bi90[q].add(t)
                if qspan >= 95 * h["qlen"] and tspan >= 95 * h["tlen"]:
                    bi95[q].add(t)
    return q90, bi90, bi95


def matching(base, extras, include, low):
    graph = {**base[1], **{q: ts for q, ts in extras[1].items() if q in include}}
    strict = {**base[2], **{q: ts for q, ts in extras[2].items() if q in include}}
    return dict(match90=stage.matching_size(graph), match95=stage.matching_size(strict),
                low90=stage.matching_size({q: ts & low for q, ts in graph.items() if ts & low}))


def audit(joins, control, extra_paf, base, extras, low, counts):
    keys = {j["key"] for j in joins.values()}
    novel = {q for q, j in joins.items() if j["key"] not in control}
    require(all(joins[q]["aa"] for q in novel), "unexpected new nucleotide placement")
    common = matching(base, extras, joins.keys() - novel, low)
    fields = dict(protein_unique=len(novel), lost_nt=len(control - keys))
    for score in SCORES:
        fields["unique_" + score] = counts[score] - common[score]
    for label, lo, hi in (("mm0", 0, 0), ("mm1_2", 1, 2), ("mm3plus", 3, 180)):
        bucket = {q for q, j in joins.items() if lo <= j["mm"] <= hi}
        fields[label] = len(bucket)
        fields["unique_" + label] = len(bucket & novel)
    fields.update(mm_bp=sum(j["mm"] for j in joins.values()), overlap_bp=sum(j["overlap"] for j in joins.values()))
    q90, bi90, _ = extras
    prior_targets = {t for ts in base[1].values() for t in ts}
    span = set()
    for h in stage.parse_paf(extra_paf):
        j = joins[h["query"]]
        if (h["block"] >= 100 and h["identity"] >= 0.95 and h["qstart"] <= j["start"] - 30
                and h["qend"] >= j["end"] + 30 and h["qend"] - h["qstart"] >= 0.9 * h["qlen"]):
            span.add(h["query"])
    conflict = 0
    for q, j in joins.items():
        a, b = (base[0].get(p, set()) for p in j["parents"])
        conflict += int(q not in span and bool(a and b) and a.isdisjoint(b))
    fields.update(extra_q90=len(q90), span90=len(span), conflict=conflict, extra_bi90=len(bi90),
                  old_only90=sum(ts <= prior_targets for ts in bi90.values()),
                  unique_q90=len(novel & q90.keys()), unique_span90=len(novel & span),
                  unique_bi90=len(novel & bi90.keys()))
    return fields


def compare(tmp, binary, index, sample, info, files, old, offset):
    eligible, low = stage.expression_groups(files[2])
    before, change = info["before"], info["change"]
    require(len(eligible) == int(old["eligible"]) == before["eligible"] and
            len(low) == int(old["low_eligible"]) == before["low"], "Salmon groups")
    fa, records, scratch = assemble(tmp, files, info, old)
    results = measure(binary, fa, offset)
    require(stage.digest(fa) == old["sha256"], "base modified")
    paf = tmp / "base.paf"
    align(fa, paf, index)
    base = edges(paf, eligible)
    frozen = {k: int(old[k]) for k in SCORES}
    require(stage.score(paf, eligible, low)[0] == frozen and
            frozen["match90"] == before["one90"] + change["delta_one90"] and
            frozen["low90"] == before["low_one"] + change["delta_low_one"], "base matching")
    length = paf.stat().st_size
    for mode in MODES:
        stats = results[mode]
        extra = tmp / (mode + ".fa")
        joins = inspect(extra, records, stats)
        if mode == "nt":
            control = {j["key"] for j in joins.values()}
        extra_paf = tmp / "extra.paf"
        align(extra, extra_paf, index)
        # Each disjoint query ID maps independently. Append only this mode's hits.
        with paf.open("r+b") as out:
            out.seek(length)
            out.truncate()
            out.write(extra_paf.read_bytes())
        counts, _ = stage.score(paf, eligible, low)
        extras = edges(extra_paf, eligible)
        require(matching(base, extras, joins, low) == counts, "combined graph mismatch")
        checks = audit(joins, control, extra_paf, base, extras, low, counts)
        n, e, m = len(records) + len(joins), len(eligible), counts["match90"]
        yield dict(sample=sample, mode=mode, **stats, **counts, base_sha256=old["sha256"],
                   outputs=n, eligible=e, low_eligible=len(low), f1_90=2 * m / (n + e),
                   precision90=m / n, recall90=m / e, **checks)
    size = scratch + sum(f.stat().st_size for f in (*tmp.iterdir(), *tmp.parent.glob("*.mmi")))
    print(f"{sample} scratch upper estimate {size / 2**20:.1f} MiB", file=sys.stderr, flush=True)


def evaluate(binary):
    for path, expected in FROZEN.items():
        require(stage.digest(path) == expected, f"changed {path}")
    panel, files = stage.panel()
    old = {r["sample"]: r for r in stage.load_accuracy(BASE, panel, files) if r["mode"] == "both"}
    with tempfile.TemporaryDirectory() as root:
        indexes = {}
        for species, ref in stage.REFS.items():
            indexes[species] = Path(root) / (species.split()[0] + ".mmi")
            subprocess.run([stage.MM2, "-t", "4", "-x", "asm5", "-d", indexes[species], ref], check=True)
        for i, (sample, info) in enumerate(panel.items()):
            print(sample, file=sys.stderr, flush=True)
            with tempfile.TemporaryDirectory(dir=root) as path:
                yield from compare(Path(path), binary, indexes[info["species"]], sample, info,
                                   files[sample], old[sample], i)


def check_rerun(rows, saved):
    with saved.open() as stream:
        expected = list(csv.DictReader(stream, delimiter="\t"))
    skip = set(RESOURCES) | {k + "_runs" for k in RESOURCES}
    require(len(expected) == len(rows) == 30, "incomplete pilot")
    for old, new in zip(expected, rows):
        require(old.keys() == new.keys(), "different evidence columns")
        for key in old.keys() - skip:
            require(str(new[key]) == old[key], f"{new['sample']} {new['mode']} changed {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--check", type=Path, help="require identical non-timing columns")
    args = parser.parse_args()
    rows = list(evaluate(args.binary.resolve(strict=True)))
    if args.check:
        check_rerun(rows, args.check)
    first = "sample mode added match90 match95 low90 wall_s cpu_s rss_mib base_sha256 added_sha256".split()
    fields = first + [k for k in rows[0] if k not in first]
    writer = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
