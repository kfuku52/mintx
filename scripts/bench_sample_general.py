"""Offline alternating release comparisons. Write raw seconds as TSV to stdout."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random
import resource
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter

from bench_sample import fixture


def library(root, reads, length, targets, paired, fmt):
    rng = random.Random(8531)
    seqs = ["".join(rng.choices("ACGT", k=1600)) for _ in range(targets)]
    # Shared ends and a mixture of abundant and rare targets.
    for i in range(1, targets, 4):
        seqs[i] = seqs[i - 1][:480] + seqs[i][480:1120] + seqs[i - 1][1120:]
    complement = str.maketrans("ACGT", "TGCA")
    path = root / ("reads." + fmt)
    stream = gzip.open(path, "wt", compresslevel=3) if fmt.endswith(".gz") else path.open("w")
    with stream as out:
        for i in range(reads // (2 if paired else 1)):
            span = rng.randrange(2 * length - 45, 2 * length + 160) if paired else length
            start = rng.randrange(1601 - span)
            target = int(targets * rng.random()**2)
            insert = seqs[target][start:start + span]
            if rng.randrange(2):
                insert = insert.translate(complement)[::-1]
            ends = [insert[:length]]
            if paired:
                ends.append(insert[-length:].translate(complement)[::-1])
            for mate, seq in enumerate(ends, 1):
                name = f"INST:123:ABCDE1234:3:1101:{i//500}:{i%500} {mate}:N:0:ACTGCTAT+AGATTACC"
                if rng.randrange(32) == 0:
                    pos = rng.randrange(length)
                    seq = seq[:pos] + rng.choice("ACGTN") + seq[pos + 1:]
                if fmt == "fa":
                    out.write(f">{name}\n{seq}\n")
                else:
                    q = "I" * length if i % 31 else "I" * (length - 7) + "!" * 7
                    out.write(f"@{name}\n{seq}\n+\n{q}\n")
    manifest = dict(sample="bench", library="L1", library_type="bulk-rna",
                    layout="PE" if paired else "SE", taxid=2759,
                    runs=[dict(id="R1", left=path.name, interleaved=paired)])
    (root / "manifest.json").write_text(json.dumps(manifest))


def results(out, sample):
    values = {}
    for path in sorted(out.rglob("*")):
        if not path.is_file() or path.name in ("summary.json", "stage.json"):
            continue
        raw = path.read_bytes()
        if path.name.endswith("report.tsv"):
            raw = b"".join(row for row in raw.splitlines(True)
                           if not row.split(b"\t")[0].endswith((b"_ms", b"_rss_bytes")))
        values[str(path.relative_to(out))] = hashlib.sha256(raw).hexdigest()
    if sample:
        data = json.loads((out / "summary.json").read_text())
        for key in ("stages", "resources"):
            del data[key]
        del data["validation"]["checkpoints_sha256"]
        del data["assembly"]["startup_us"]
        report = data["assembly"]["report"]
        data["assembly"]["report"] = {k: v for k, v in report.items()
                                      if not k.endswith(("_ms", "_rss_bytes"))}
        values.update(data)
    return values


def cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def compare(args, root, name, command):
    expected = None
    trials = []
    sample = command[0] == "sample"
    for i in range(args.repeats + 1):
        pair = {}
        for j in (i % 2, 1 - i % 2):
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                out = Path(tmp)
                dest = out / "sample" if sample else out / "assembly.fa"
                before = cpu()
                start = perf_counter()
                subprocess.run([args.binary[j], *command, "-o", dest], cwd=root, check=True)
                pair[j] = (perf_counter() - start, cpu() - before)
                actual = results(dest if sample else out, sample)
                if expected is None:
                    path = dest / "assembly/report.tsv" if sample else out / "assembly.report.tsv"
                    report = dict(line.split("\t") for line in path.read_text().splitlines())
                    if int(report["output_records"]) == 0:
                        raise ValueError(f"{name} produced no transcripts")
                    print(name, "nodes", report["graph_nodes"], "transcripts",
                          report["output_records"], "fragment scratch bytes",
                          report["fragment_scratch_bytes"], file=sys.stderr)
                    expected = actual
                if actual != expected:
                    keys = set(actual) | set(expected)
                    diff = [k for k in keys if actual.get(k) != expected.get(k)]
                    raise ValueError(f"{name} trial {i} binary {j} differs in {diff}")
        if i:
            row = pair[0] + pair[1]
            trials.append(row)
            print(name, i, *(f"{v:.6f}" for v in row), sep="\t", flush=True)
    print(name, "equivalent runs", 2 * (args.repeats + 1), "medians",
          *(round(median(col), 6) for col in zip(*trials)), file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", nargs=2, type=Path)
    parser.add_argument("--repeats", type=int, default=6)
    args = parser.parse_args()
    args.binary = [p.resolve() for p in args.binary]
    if args.repeats < 2:
        parser.error("need at least two repeats")
    sample = ["sample", "--manifest", "manifest.json", "--organism", "eukaryote",
              "--genetic-code", "1"]
    print("case\tpair\tbase_wall\tbase_cpu\tnew_wall\tnew_cpu")
    for name, reads, length, targets, paired, fmt, threads in [
        ("numeric", 180000, 150, 50, False, "fq", 1),
        ("short", 300000, 75, 96, False, "fq", 4),
        ("paired", 200000, 151, 320, True, "fq", 4),
        ("longer", 120000, 250, 120, False, "fq", 1),
        ("gzip", 160000, 125, 160, True, "fq.gz", 4),
        ("fasta", 140000, 190, 650, False, "fa", 1),
    ]:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            if name == "numeric":
                fixture(root, reads)
            else:
                library(root, reads, length, targets, paired, fmt)
            cmd = ["assemble", "-i", "reads.fa"] if fmt == "fa" else sample
            compare(args, root, name, [*cmd, "-t", str(threads)])
            if name == "longer":
                compare(args, root, "limited", [*cmd, "-t", "1", "--max-memory", "64M"])
                compare(args, root, "assemble", ["assemble", "-i", "reads.fq", "-t", "4"])


if __name__ == "__main__":
    main()
