"""Four-way v3 ORF comparison on the local outer-links bulk panel. TSV to stdout."""

import argparse
import csv
import hashlib
import json
import os
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

if __package__:
    from .evaluate_real_rnaseq_assemblies import REFERENCE_ALIGNMENT_OPTIONS, parse_paf, read_fasta
    from .low_expression_paths import expression_groups
    from .one_to_one_recovery import matching_size
else:
    from evaluate_real_rnaseq_assemblies import REFERENCE_ALIGNMENT_OPTIONS, parse_paf, read_fasta
    from low_expression_paths import expression_groups
    from one_to_one_recovery import matching_size


WORK = Path("work")
MINTX = WORK / "outer-20261223/candidate"
MM2 = WORK / "v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2"
PRIOR = Path("docs/evidence/v3_orf_outer_links_2026-12-23.json")
PLANT = WORK / "shirokane-v3-busco-20261220"
ISO = WORK / "dec19-isoforms"
REFS = {"Arabidopsis thaliana": PLANT / "reference.fa.gz",
        "Drosophila melanogaster": ISO / "flyref/Drosophila_melanogaster.BDGP6.54.cdna.all.fa.gz"}
FLAGS = {"default": [], "extend": ["--extend-orfs"], "branch": ["--orf-branches"],
         "both": ["--extend-orfs", "--orf-branches"]}
REPEAT = {"SRR22878494", "SRR27930027"}


def libraries():
    """Use just the scored mates and quantification, even in a full work tree."""
    def files(root, mates="r{}.fq.gz", quant="salmon/quant.sf"):
        return root / mates.format(1), root / mates.format(2), root / quant

    yield "SRR22878494", files(WORK / "dec02-evening/comparison/holdout", "data/reads_{}.fq.gz")
    yield "DRR016127", files(WORK / "real-rnaseq-drr016127-1m-20260720",
                            "data/DRR016127.seed20260720.n1m_{}.fq.gz", "metrics/salmon_tair10/quant.sf")
    yield "SRR27930027", files(ISO / "fly150", "reads_{}.fq.gz")
    yield "SRR11541883", files(ISO / "fly75", "SRR11541883_{}.fastq.gz")
    yield "SRR5285888", files(ISO / "plant75", "SRR5285888_{}.fastq.gz")
    for sample in ("SRR11214545", "SRR5285482", "SRR15294172"):
        yield sample, files(PLANT / "input" / sample, quant="quant.sf")
    yield "ERR16803549", files(WORK / "dec20-fragments/newplant")
    yield "ERR16804251", files(WORK / "dec20-fragments/replicate")
    yield "SRR4733601", files(WORK / "dec20-fragments/newfly")
    yield "SRR12141748", files(WORK / "dec20-ends/newath")
    yield "SRR8270463", files(WORK / "dec20-ends/newdm")
    yield "SRR5304369", files(WORK / "dec20-continuation/newleaf")
    yield "SRR5262995", files(WORK / "dec20-continuation/newbulk")


def digest(*paths):
    h = hashlib.sha256()
    for path in paths:
        with path.open("rb") as stream:
            while chunk := stream.read(1024 * 1024):
                h.update(chunk)
    return h.hexdigest()


def order(offset):
    modes = list(FLAGS)
    i = offset % len(modes)
    return modes[i:] + modes[:i]


def timed(command):
    start = time.perf_counter()
    with subprocess.Popen(command) as child:
        _, status, usage = os.wait4(child.pid, 0)
        wall = time.perf_counter() - start
        child.returncode = os.waitstatus_to_exitcode(status)
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, command)
    # Darwin reports bytes, Linux reports KiB.
    rss = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    return wall, usage.ru_utime + usage.ru_stime, rss


def assemble(tmp, inputs, offset, pairs, repeats=0):
    """With repeats=0 produce one untimed FASTA per mode for evaluation."""
    left, right, _ = inputs
    report = tmp / "report"
    results = {}
    runs = defaultdict(list)
    for round_no in range(-1, repeats):
        modes = order(offset + round_no)
        if round_no < 0 and repeats == 1:
            modes = modes[:1]  # one full warm-up on the other libraries
        for mode in modes:
            fasta = tmp / f"{mode}.fa"
            command = [MINTX, "assemble", "-1", left, "-2", right, "-t", "4",
                       *FLAGS[mode], "-o", fasta, "--report", report, "--scratch-dir", tmp]
            if round_no < 0:
                subprocess.run(command, check=True)
            else:
                runs[mode].append(timed(command))
            data = dict(csv.reader(report.read_text().splitlines(), delimiter="\t"))
            if (data["engine"], data["organism"], data["threads"], int(data["input_records"])) != (
                    "v3", "eukaryote", "4", 2 * pairs):
                raise ValueError(f"unexpected assembly settings or depth for {left}")
            stats = dict(outputs=int(data["output_records"]), sha256=digest(fasta),
                         extended=int(data.get("orf_extensions", 0)),
                         appended=int(data.get("orf_branch_paths", 0)))
            if results.setdefault(mode, stats) != stats:
                raise ValueError(f"inconsistent {mode} output for {left}")
    for mode, values in runs.items():
        for name, series in zip(("wall_s", "cpu_s", "rss_mib"), zip(*values)):
            results[mode][name] = round(statistics.median(series), 6)
            results[mode][name + "_runs"] = ",".join(f"{value:.6f}" for value in series)
    return results


def check_fasta(tmp, stats):
    original = {}
    for mode in FLAGS:
        path = tmp / f"{mode}.fa"
        seqs = {key: seq for key, _, seq in read_fasta(path)}
        if len(seqs) != stats[mode]["outputs"]:
            raise ValueError(f"missing or duplicate FASTA IDs in {mode}")
        if mode == "default":
            original = seqs
        elif mode == "extend":
            if list(original) != list(seqs) or any(
                    not (seqs[q].startswith(s) or seqs[q].endswith(s)) for q, s in original.items()):
                raise ValueError("extension changed IDs, order or original sequence")
            if sum(seqs[q] != s for q, s in original.items()) != stats[mode]["extended"]:
                raise ValueError("extension count mismatch")
        else:
            base = "default" if mode == "branch" else "extend"
            if (not path.read_bytes().startswith((tmp / f"{base}.fa").read_bytes())
                    or len(seqs) != len(original) + stats[mode]["appended"]
                    or stats[mode]["extended"] != stats[base]["extended"]):
                raise ValueError(f"{mode} did not append as reported")


def score(paf, eligible, low):
    graphs = {name: defaultdict(set) for name in ("match90", "match95", "low90")}
    queries = set()
    for h in parse_paf(paf):
        if h["identity"] < 0.95 or h["block"] < 100:
            continue
        q, t = h["query"], h["target"]
        qc = (h["qend"] - h["qstart"]) / h["qlen"]
        tc = (h["tend"] - h["tstart"]) / h["tlen"]
        if qc >= 0.9:
            queries.add(q)  # any catalogue hit, even if partial on the target
        if t not in eligible or min(qc, tc) < 0.9:
            continue
        graphs["match90"][q].add(t)
        if min(qc, tc) >= 0.95:
            graphs["match95"][q].add(t)
        if t in low:
            graphs["low90"][q].add(t)
    counts = {k: matching_size(g) for k, g in graphs.items()}
    hits = {k: {t for ts in g.values() for t in ts} for k, g in graphs.items()}
    return counts, dict(hits, query90=queries)


def compare(tmp, sample, inputs, offset, prior, index):
    before, change = prior["before"], prior["change"]
    eligible, low = expression_groups(inputs[2])
    if (len(eligible), len(low)) != (before["eligible"], before["low"]):
        raise ValueError(f"{sample} expression groups differ from prior")
    fingerprint = digest(*inputs)
    stats = assemble(tmp, inputs, offset, prior["pairs"])
    check_fasta(tmp, stats)
    if stats["both"]["sha256"] != change["sha256"]["tx.fa"]:
        raise ValueError(f"{sample} both FASTA differs from prior")
    paf = tmp / "cdna.paf"
    for mode in FLAGS:
        with paf.open("wb") as out:
            subprocess.run([MM2, "-t", "4", *REFERENCE_ALIGNMENT_OPTIONS, index, tmp / f"{mode}.fa"],
                           stdout=out, check=True)
        counts, hits = score(paf, eligible, low)
        if mode == "default":
            baseline = hits
        m, n = counts["match90"], stats[mode]["outputs"]
        if mode == "both" and (n, m, counts["low90"]) != (
                before["output_records"] + change["added"], before["one90"] + change["delta_one90"],
                before["low_one"] + change["delta_low_one"]):
            raise ValueError(f"{sample} both metrics differ from prior")
        row = dict(sample=sample, mode=mode, eligible=len(eligible), outputs=n, **counts)
        row.update(stats[mode])
        row.update(species=prior["species"], pairs=prior["pairs"], low_eligible=len(low),
                   precision90=m / n, recall90=m / len(eligible), f1_90=2 * m / (n + len(eligible)),
                   inputs_sha256=fingerprint)
        for key, ids in hits.items():
            row[key + "_id_gain"] = len(ids - baseline[key])
            row[key + "_id_loss"] = len(baseline[key] - ids)
        yield row


def panel():
    prior = json.loads(PRIOR.read_text())
    samples = prior["other_bulk"]["samples"]
    inputs = dict(libraries())
    if len(samples) != 15 or inputs.keys() != samples.keys():
        raise ValueError("expected the 15 outer-links bulk libraries")
    if (digest(MINTX) != prior["candidate_binary_sha256"]
            or subprocess.check_output([MM2, "--version"], text=True).strip() != prior["minimap2"]
            or list(REFERENCE_ALIGNMENT_OPTIONS) != prior["reference_options"]):
        raise ValueError("binary, minimap2 version or alignment options differ from prior")
    return samples, inputs


def evaluate(samples, inputs):
    rows = []
    with tempfile.TemporaryDirectory() as root:
        indexes = {}
        for species, ref in REFS.items():
            indexes[species] = Path(root) / (species.split()[0] + ".mmi")
            subprocess.run([MM2, "-t", "4", "-x", "asm5", "-d", indexes[species], ref], check=True)
        for i, (sample, info) in enumerate(samples.items()):
            print(sample, file=sys.stderr, flush=True)
            with tempfile.TemporaryDirectory(dir=root) as path:
                rows.extend(compare(Path(path), sample, inputs[sample], i, info, indexes[info["species"]]))
    return rows


def load_accuracy(tsv, samples, inputs):
    """Resume from the scored rows only if the full panel and inputs agree."""
    with tsv.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    keys = {(sample, mode) for sample in samples for mode in FLAGS}
    if len(rows) != len(keys) or {(r["sample"], r["mode"]) for r in rows} != keys:
        raise ValueError("incomplete or duplicate comparison rows")
    hashes = {s: digest(*files) for s, files in inputs.items()}
    for row in rows:
        if row["inputs_sha256"] != hashes[row["sample"]]:
            raise ValueError(f"changed inputs for {row['sample']}")
        prior_hash = samples[row["sample"]]["change"]["sha256"]["tx.fa"]
        if row["mode"] == "both" and row["sha256"] != prior_hash:
            raise ValueError(f"{row['sample']} both FASTA differs from prior")
        for key in ("outputs", "extended", "appended"):
            row[key] = int(row[key])
    return rows


def benchmark(rows, samples, inputs):
    by_key = {(r["sample"], r["mode"]): r for r in rows}
    for i, (sample, info) in enumerate(samples.items()):
        print(sample, file=sys.stderr, flush=True)
        repeats = 4 if sample in REPEAT else 1
        with tempfile.TemporaryDirectory() as path:
            stats = assemble(Path(path), inputs[sample], i, info["pairs"], repeats)
        for mode, result in stats.items():
            row = by_key[sample, mode]
            if any(row[k] != result[k] for k in ("sha256", "outputs", "extended", "appended")):
                raise ValueError(f"{sample} {mode} timed output differs from evaluation")
            row.update(result, repeats=repeats)


def write_tsv(rows):
    first = "sample mode eligible outputs match90 match95 low90 wall_s cpu_s rss_mib sha256".split()
    fields = first + [key for key in rows[0] if key not in first]
    writer = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--accuracy-only", action="store_true", help="leave resource columns empty")
    phase.add_argument("--time-only", type=Path, metavar="TSV", help="time against saved accuracy rows")
    args = parser.parse_args()
    samples, inputs = panel()
    rows = load_accuracy(args.time_only, samples, inputs) if args.time_only else evaluate(samples, inputs)
    if not args.accuracy_only:
        benchmark(rows, samples, inputs)
    write_tsv(rows)
