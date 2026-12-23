"""Rebuild and audit the current v3 default on the frozen 15-library panel."""

import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

if __package__:
    from . import orf_default_comparison as panel, low_expression_stages as stages
else:
    import orf_default_comparison as panel
    import low_expression_stages as stages


FROZEN = Path("docs/evidence/v3_orf_default_comparison.tsv")
HASHES = {
    FROZEN: "505831e89353e310ee73c8193a8ca8af28cdd3a935e6efaf581b18d8ac9acc56",
    panel.MM2: "c37b80e3aeb47770d3e83896f8bc5be090610291da337d946f9564f7e4145335",
    panel.REFS["Arabidopsis thaliana"]: "4a4302c4d5320cd8c26437bbb307145de63d749585931a144c40f5ffe47cbfe8",
    panel.REFS["Drosophila melanogaster"]: "9ddb50ca3eb4f8612b4402b7328ab3655ebf68164abb4604d6d00f3e127106d4",
}


def frozen():
    for file, expected in HASHES.items():
        if panel.digest(file) != expected:
            raise ValueError(f"digest mismatch for {file}")
    with FROZEN.open() as src:
        rows = [r for r in csv.DictReader(src, delimiter="\t") if r["mode"] == "branch"]
    libraries = dict(panel.libraries())
    if len(rows) != 15 or {r["sample"] for r in rows} != libraries.keys():
        raise ValueError("incomplete or duplicate branch panel")
    return rows, libraries


def run(*command, output=None, cwd=None, env=None):
    if output is None:
        subprocess.run(command, cwd=cwd, env=env, check=True)
    else:
        with output.open("wb") as out:
            subprocess.run(command, stdout=out, cwd=cwd, env=env, check=True)


def check_release(fasta, report, expected):
    sha = panel.digest(fasta)
    with fasta.open("rb") as src:
        count = sum(line.startswith(b">") for line in src)
    if (sha != expected["sha256"] or count != int(expected["outputs"])
            or int(report["output_records"]) != count):
        raise ValueError(f"FASTA bytes or count differ for {fasta}")
    if (report["engine"], report["organism"], report["threads"], int(report["input_records"]),
            report["orf_branch_paths"], report.get("orf_extensions")) != (
            "v3", "eukaryote", "4", 2 * int(expected["pairs"]), expected["appended"], None):
        raise ValueError(f"unexpected settings or pair/ORF count for {fasta}")
    return sha


def assemble(binary, tmp, files, expected, probe=False):
    tag = "probe" if probe else "base"
    fasta = tmp / f"{tag}.fa"
    report = tmp / f"{tag}.report"
    run(binary.resolve(), "assemble", "-1", files[0].resolve(), "-2", files[1].resolve(),
        "-t", "4", "-o", fasta, "--report", report, "--scratch-dir", tmp,
        *(["--filtered", tmp / "filtered.fa"] if probe else []), cwd=tmp)
    data = dict(csv.reader(report.read_text().splitlines(), delimiter="\t"))
    sha = check_release(fasta, data, expected)
    return data, sha


def align(index, fasta, paf):
    run(panel.MM2, "-t", "4", *panel.REFERENCE_ALIGNMENT_OPTIONS, index, fasta, output=paf)


def reference(tmp, species):
    ref = panel.REFS[species]
    index = tmp / (species.split()[0] + ".mmi")
    if not index.exists():
        run(panel.MM2, "-t", "4", "-x", "asm5", "-d", index, ref)
    seqs = {}
    for name, _, seq in panel.read_fasta(ref):
        if name in seqs:
            raise ValueError(f"duplicate reference {name}")
        seqs[name] = seq
    catalog = tmp / "catalog"
    catalog.write_text("".join(s + "\n" for s in seqs.values()))
    return index, catalog, seqs


def baseline(root, tmp, row, files, coverage=False):
    if panel.digest(*files) != row["inputs_sha256"]:
        raise ValueError(f"changed input for {row['sample']}")
    eligible, low = panel.expression_groups(files[2])
    if (len(eligible), len(low)) != (int(row["eligible"]), int(row["low_eligible"])):
        raise ValueError("expression groups differ")
    index, catalog, seqs = reference(root, row["species"])
    report, sha = assemble(root / "target/release/mintx", tmp, files, row)
    k = int(report["k"])
    paf = tmp / "base.paf"
    align(index, tmp / "base.fa", paf)
    scores, hits = panel.score(paf, eligible, low)
    if any(n != int(row[key]) for key, n in scores.items()):
        raise ValueError("match counts differ from frozen panel")
    queries = tmp / "low"
    queries.write_text("".join(f"{name}\t{seqs[name]}\n" for name in sorted(low)))
    run(root / "raw", str(k), row["pairs"], *files[:2], queries, catalog,
        *(["--coverage"] if coverage else []), output=tmp / "raw.tsv")
    with (tmp / "raw.tsv").open() as src:
        raw = list(csv.DictReader(src, delimiter="\t"))
    if len(raw) != len(low) or {r["target"] for r in raw} != low:
        raise ValueError("raw audit incomplete")
    for r in raw:
        for key in r.keys() - {"target"}:
            if r[key] != ".":
                r[key] = int(r[key])
        r["edge"] = r["target"] in hits["low90"]
    stats = dict(sample=row["sample"], low=len(low), matched=scores["low90"],
                 competition=len(hits["low90"]) - scores["low90"], base_sha256=sha,
                 species=row["species"].split()[0], k=k, outputs=int(report["output_records"]),
                 appended=int(report["orf_branch_paths"]))
    return stats, raw, seqs, index


def build(root):
    cargo = ("cargo", "build", "--release", "--locked", "--offline", "-j4", "--bin", "mintx")
    run(*cargo, env=dict(os.environ, CARGO_TARGET_DIR=str(root / "target")))
    run("rustc", "--edition=2021", "-O", "bench/low_expression_attrition.rs", "-o", root / "raw")
    source = prepare_probe(root)
    run(*cargo, cwd=source, env=dict(os.environ, CARGO_TARGET_DIR=str(root / "instrumented-target")))


def prepare_probe(root):
    source = root / "instrumented"
    source.mkdir()
    for name in ("Cargo.lock", "Cargo.toml"):
        shutil.copyfile(name, source / name)
    for folder in ("src", "crates"):
        shutil.copytree(folder, source / folder)
    run("patch", "-s", "-p1", "-F0", "-i", Path("bench/low_expression_probe.patch").resolve(), cwd=source)
    shutil.copyfile("bench/low_expression_stages.rs", source / "crates/mintx-v3/src/paths/probe.rs")
    shutil.copyfile("bench/low_expression_coverage.rs", source / "crates/mintx-v3/src/paths/low_expression_coverage.rs")
    return source


def trace(root, tmp, row, files, watched, seqs):
    (tmp / "watch").write_text("".join(
        f"{name}\t{seqs[name]}\t{r['start']}\t{r['start'] + r['raw']}\n"
        for name, r in watched.items()))
    report, _ = assemble(root / "instrumented-target/release/mintx", tmp, files, row, probe=True)
    return report


def diagnose(root, tmp, row, files, coverage=False):
    stats, rows, seqs, index = baseline(root, tmp, row, files, coverage)
    if coverage:
        (tmp / "coverage").write_text("".join(
            f"{r['target']}\t{seqs[r['target']]}\n" for r in rows
            if r["edge"] or 10 * r["covered"] >= 9 * r["length"]))
    watched = {r["target"]: r for r in rows if stages.passes(r, "raw", 80)}
    report = trace(root, tmp, row, files, watched, seqs)
    if (int(report["k"]) != stats["k"]
            or (tmp / "probe.fa").read_bytes() != (tmp / "base.fa").read_bytes()):
        raise ValueError("instrumentation changed k or FASTA bytes")
    stages.graphs(tmp, watched)
    queries = stages.transition_queries(tmp, seqs, watched, stats["k"])
    results = []
    if queries:
        txt = tmp / "queries"
        txt.write_text("".join(f"{key}\t{seq}\n" for key, seq in queries.items()))
        run(root / "raw", str(stats["k"]), row["pairs"], *files[:2], txt, "--crossings",
            output=tmp / "crossings")
        results = (tmp / "crossings").read_text().splitlines()
    stages.add_crossings(watched, queries, results)
    stages.linear(tmp, watched, seqs, report)
    align(index, tmp / "filtered.fa", tmp / "filtered.paf")
    stages.alignments(tmp, rows, stats["matched"])
    stats = stages.summarize(stats, rows)
    stats["filtered_records"] = sum(int(report[f"filtered_{k}_records"]) for k in stages.FILTERS)
    stats["filtered_rescue"] = sum(not r["edge"] and r["filtered_hit"] != "." for r in rows)
    stats["inputs_sha256"] = row["inputs_sha256"]
    for r in rows:
        r.update(sample=row["sample"], stage=stages.classify(r), stage80=stages.classify(r, 80),
                 stage85=stages.classify(r, 85), stage95=stages.classify(r, 95))
    return stats, rows


SUMMARY = "sample low matched competition insufficient construction simplification path output unresolved base_sha256"
DETAIL = ("sample target stage length start raw twice unique unique2 min_pairs built fraction "
          "simplified compact bridged proposal filtered final exact_tx exact_paf best_paf filtered_hit "
          "nodes repeat unused_nodes unused_links min_link crossings gap_links")
ALL = (DETAIL + " assignment can_lose stage80 stage85 stage95 built_missing built_gaps fraction_missing fraction_gaps "
       "simplified_missing simplified_gaps spans witness")


def write(out, rows, fields):
    writer = csv.DictWriter(out, fields.split(), delimiter="\t", lineterminator="\n",
                            restval=".", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=dict(panel.libraries()), help="one library only")
    parser.add_argument("--supported", type=Path, help="write concise primary no-edge cohort")
    parser.add_argument("--targets", type=Path, help="write all low targets including edge controls")
    args = parser.parse_args()
    if args.supported and args.targets and args.supported.resolve() == args.targets.resolve():
        parser.error("use separate detail files")
    rows, files = frozen()
    summary, details = [], []
    with tempfile.TemporaryDirectory(prefix="mintx-attrition-") as root:
        root = Path(root).resolve()
        build(root)
        for row in rows:
            sample = row["sample"]
            if args.sample and sample != args.sample:
                continue
            print(sample, file=sys.stderr, flush=True)
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                stats, targets = diagnose(root, Path(tmp), row, files[sample])
                summary.append(stats)
                details.extend(targets)
    if not args.sample and tuple(sum(s[k] for s in summary) for k in
                                 ("low", "matched", "outputs", "appended")) != (62454, 233, 233492, 153):
        raise ValueError("panel totals differ")
    if args.supported:
        with args.supported.open("w") as out:
            write(out, (r for r in details if r["stage"] in stages.GATES), DETAIL)
    if args.targets:
        with args.targets.open("w") as out:
            write(out, details, ALL)
    write(sys.stdout, summary, SUMMARY + " " + " ".join(k for k in summary[0] if k not in SUMMARY.split()))


if __name__ == "__main__":
    main()
