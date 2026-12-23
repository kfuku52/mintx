"""Evaluate one- and two-fragment gates on the frozen branch-only panel. TSV to stdout."""

import argparse
import csv
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

if __package__:
    from . import protein_syncmer_pilot as pilot
else:
    import protein_syncmer_pilot as pilot

stage = pilot.stage
require = pilot.require
MODES = ("nt", "pe1", "pe2")
EVIDENCE = Path("docs/evidence/v3_paired_end_rescue.tsv")
NT_SOURCE = Path("bench/protein_syncmer_pilot.rs")
PE_SOURCE = Path("bench/paired_end_rescue.rs")
NT_SHA = "890d054057b4a8bbe536baa6d81859d15209a9b2dda8ecfeb8417b2008b4a246"
FIRST = "sample mode added match90 match95 low90 span90 conflict base_sha256 added_sha256".split()
AUDIT = "extra_q90 span90 conflict extra_bi90 old_only90 mm0 mm1_2 mm3plus".split()


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def baseline():
    require(stage.digest(pilot.BASE) == pilot.FROZEN[pilot.BASE], "changed stage-one evidence")
    return {r["sample"]: r for r in read_rows(pilot.BASE) if r["mode"] == "branch"}


def assemble(tmp, files, old):
    require(stage.digest(*files) == old["inputs_sha256"], "changed reads or quantification")
    fa, report = tmp / "base.fa", tmp / "report"
    subprocess.run([stage.MINTX, "assemble", "-1", files[0], "-2", files[1], "-t", "4",
                    "--orf-branches", "-o", fa, "--report", report, "--scratch-dir", tmp],
                   check=True, stdout=sys.stderr)
    data = dict(csv.reader(report.read_text().splitlines(), delimiter="\t"))
    require((data["engine"], data["organism"], data["threads"]) == ("v3", "eukaryote", "4")
            and int(data["input_records"]) == 2 * int(old["pairs"])
            and int(data.get("orf_branch_paths", 0)) == int(old["appended"])
            and int(data.get("orf_extensions", 0)) == int(old["extended"]) == 0, "assembly settings")
    require(stage.digest(fa) == old["sha256"], "branch SHA")
    records = [(q, seq) for q, _, seq in stage.read_fasta(fa)]
    require(len(records) == len(dict(records)) == int(old["outputs"]) == int(data["output_records"]),
            "branch record count")
    return fa, records, int(data.get("fragment_scratch_bytes", 0))


def times(runs):
    result = {}
    for key, series in zip(pilot.RESOURCES, zip(*runs)):
        values = [round(x, 6) for x in series]
        result[key] = f"{statistics.median(values):.7f}"
        result[key + "_runs"] = ",".join(f"{v:.6f}" for v in values)
    return result


def measure(bins, fa, files, offset, repeats):
    """Bootstrap nt, warm both, then alternate order using identical nt bytes."""
    nt, pe1, pe2 = [fa.with_name(m + ".fa") for m in MODES]
    commands = {
        "nt": [bins[0], "nt", fa, nt],
        "pe": [bins[1], fa, nt, files[0], files[1], pe1, pe2],
    }
    seen, runs = {}, {"nt": [], "pe": []}
    for i in range(-1, repeats):
        order = ("nt", "pe") if i < 0 or (i + offset) % 2 == 0 else ("pe", "nt")
        for step in order:
            stats = fa.with_name(step + ".txt")
            outputs = [nt] if step == "nt" else [pe1, pe2]
            if step == "pe" and i >= 0:
                for path in outputs:
                    path.unlink()  # only our previous round's temporary files
            elapsed = pilot.run_pass(commands[step], stats)
            signature = tuple(stage.digest(p) for p in [stats, *outputs])
            require(seen.setdefault(step, signature) == signature, f"inconsistent {step} pass")
            if i >= 0:
                runs[step].append(elapsed)
    for mode, expected in zip(MODES, seen["nt"][1:] + seen["pe"][1:]):
        require(stage.digest(fa.with_name(mode + ".fa")) == expected, "changed extras")
    return {step: times(values) for step, values in runs.items()}


def counters(line):
    return {key: int(value) for key, value in (field.split("=") for field in line.split())}


def verify_support(tmp, records, pairs):
    nt = tmp / "nt.fa"
    stats = counters((tmp / "nt.txt").read_text())
    require(stats["aa_added"] == 0 and stats["aa_candidates"] == 0, "unexpected translated seed")
    joins = pilot.inspect(nt, records, stats)
    lines = (tmp / "pe.txt").read_text().splitlines()
    summary = counters(lines[0])
    require(summary["pairs"] == pairs and len(lines) == 1 + len(joins), "pair or proposal count")
    support = {}
    for q, line in zip(joins, lines[1:]):
        name, raw, distinct = line.split()
        raw, distinct = int(raw), int(distinct)
        require(name == q and 0 <= distinct <= raw and bool(raw) == bool(distinct), "pair accounting")
        support[q] = raw, distinct
    require(sum(a for a, _ in support.values()) <= pairs, "reused pairs")
    entries = {q: f">{header}\n{seq}\n".encode() for q, header, seq in stage.read_fasta(nt)}
    groups = {}
    for threshold, mode in enumerate(MODES):
        group = {q: j for q, j in joins.items() if support[q][1] >= threshold}
        require((tmp / (mode + ".fa")).read_bytes() == b"".join(entries[q] for q in group),
                f"{mode} FASTA differs from ordered subset")
        groups[mode] = group
    return groups, support, summary["anchors"]


def compare(tmp, bins, index, files, old, offset):
    sample = old["sample"]
    fa, records, spill = assemble(tmp, files, old)
    repeats = 4 if sample in stage.REPEAT else 1
    timing = measure(bins, fa, files, offset, repeats)
    require(stage.digest(fa) == old["sha256"], "modified base")
    groups, support, anchors = verify_support(tmp, records, int(old["pairs"]))

    eligible, low = stage.expression_groups(files[2])
    require(len(eligible) == int(old["eligible"]) and len(low) == int(old["low_eligible"]),
            "Salmon groups")
    paf = tmp / "base.paf"
    pilot.align(fa, paf, index)
    length = paf.stat().st_size
    base = pilot.edges(paf, eligible)
    frozen = {k: int(old[k]) for k in pilot.SCORES}
    require(stage.score(paf, eligible, low)[0] == frozen, "branch metrics")
    prev = None
    for mode, joins in groups.items():
        extra, hits = tmp / (mode + ".fa"), tmp / "extra.paf"
        pilot.align(extra, hits, index)
        edges = pilot.edges(hits, eligible)
        # Recompute maximum matching on the actual combined hits. Independently
        # check against subsets of the unfiltered graph using integer cutoffs.
        with paf.open("r+b") as out:
            out.seek(length)
            out.truncate()
            out.write(hits.read_bytes())
        if mode == "nt":
            unfiltered = edges
        counts, _ = stage.score(paf, eligible, low)
        require(counts == pilot.matching(base, unfiltered, joins, low), "combined scoring")
        require(all(frozen[k] <= counts[k] <= (prev or counts)[k] for k in pilot.SCORES),
                "non-monotone matching")
        prev = counts
        keys = {j["key"] for j in joins.values()}
        audit = pilot.audit(joins, keys, hits, base, edges, low, counts)
        n, e, m = len(records) + len(joins), len(eligible), counts["match90"]
        yield dict(sample=sample, mode=mode, added=len(joins), **counts,
                   base_sha256=old["sha256"], added_sha256=stage.digest(extra),
                   base90=frozen["match90"], base95=frozen["match95"], base_low90=frozen["low90"],
                   outputs=n, eligible=e, low_eligible=len(low), f1_90=2*m/(n+e),
                   precision90=m/n, recall90=m/e, **{key: audit[key] for key in AUDIT},
                   pairs=old["pairs"], anchors=anchors, raw_pairs=sum(support[q][0] for q in joins),
                   fragments=sum(support[q][1] for q in joins),
                   **timing["nt" if mode == "nt" else "pe"])
    size = spill + sum(p.stat().st_size for d in [tmp, tmp.parent] for p in d.iterdir() if p.is_file())
    print(f"{sample} scratch estimate {size / 2**20:.1f} MiB", file=sys.stderr, flush=True)


def evaluate(sample=None):
    old = baseline()
    panel, inputs = stage.panel()
    require(panel.keys() == old.keys() and stage.digest(NT_SOURCE) == NT_SHA,
            "changed panel or nucleotide pilot")
    require(stage.digest(stage.MM2) == pilot.FROZEN[stage.MM2], "minimap2 SHA")
    if sample and sample not in panel:
        raise ValueError(f"unknown sample {sample}")
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        bins = [root / "nt", root / "support"]
        for src, binary in zip([NT_SOURCE, PE_SOURCE], bins):
            subprocess.run(["rustc", "--edition=2021", "-O", src, "-o", binary], check=True)
        indexes = {}
        for offset, (name, info) in enumerate(panel.items()):
            if sample and name != sample:
                continue
            print(name, file=sys.stderr, flush=True)
            species = info["species"]
            require(old[name]["species"] == species and int(old[name]["pairs"]) == info["pairs"],
                    "changed species or depth")
            if species not in indexes:
                ref = stage.REFS[species]
                require(stage.digest(ref) == pilot.FROZEN[ref], "reference SHA")
                indexes[species] = root / (species.split()[0] + ".mmi")
                subprocess.run([stage.MM2, "-t", "4", "-x", "asm5", "-d", indexes[species], ref],
                               check=True, stdout=sys.stderr)
            with tempfile.TemporaryDirectory(dir=root) as path:
                yield from compare(Path(path), bins, indexes[species], inputs[name], old[name], offset)


def check(rows, saved, sample=None):
    expected = [r for r in read_rows(saved) if not sample or r["sample"] == sample]
    skip = set(pilot.RESOURCES) | {k + "_runs" for k in pilot.RESOURCES}
    require(len(expected) == len(rows) == (3 if sample else 45), "incomplete evidence")
    for old, new in zip(expected, rows):
        require(old.keys() == new.keys(), "changed columns")
        for key in old.keys() - skip:
            require(old[key] == str(new[key]), f"{new['sample']} {new['mode']} changed {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=dict(stage.libraries()))
    parser.add_argument("--check", type=Path, help="compare all non-resource fields to saved TSV")
    args = parser.parse_args()
    rows = list(evaluate(args.sample))
    if args.check:
        check(rows, args.check, args.sample)
    writer = csv.DictWriter(sys.stdout, FIRST + [k for k in rows[0] if k not in FIRST],
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
