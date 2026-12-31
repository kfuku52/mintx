"""Offline paired CLI benchmark for Linux and macOS (Python 3.9+)."""

import argparse
import gzip
import hashlib
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import cli_performance_fixtures
import coassemble_performance as co


def workloads(t):
    mates = "-1 ../1.fq.gz -2 ../2.fq.gz"
    fixed = f"quant {mates} --transcripts ../targets.fa -o q.tsv"
    short = f"assemble {mates} -o result.fa"
    joint = f"workflow coassemble --plan ../full.json -o catalog -t {t} --quant"
    long = "assemble --long ../panel/{} --long-platform {} -o result.fa"
    return {
        "short": f"{short} -t {t}",
        "uncorrected": f"{short} -t {t} --correction off",
        "bounded": f"{short} -t 1 --max-memory 256MiB --max-reads 40000 --fragment-storage disk",
        "quant": f"{fixed} -t {t}",
        "bias": f"quant --transcripts ../targets.fa -1 ../biased.fq -t {t} -o q.tsv",
        "quality": f"{fixed} -t 1 --quality-aware --trim-quality",
        "coassemble": joint,
        "co-capped": joint + " --max-memory 96MiB",
        "long": long.format("rna.fa", "ont-drna") + f" -t {t}",
        "perfect": long.format("perfect.fa", "pacbio") + f" -t {t}",
        "long-quant": f"long-quant --long ../panel/noisy.fa --long-platform ont-cdna -t {t} "
                      "--transcripts ../panel/ref.fa -o q.tsv --supported supported.fa "
                      "--representatives reps.fa --representative-map map.tsv "
                      "--representative-quant groups.tsv",
        "native": "swissprot annotate --mode native --query ../targets.fa "
                  "--swissprot-fasta ../proteins.fa --no-auto-download-db "
                  f"--evidence-out hits.tsv --threads {t}",
    }


def execute(binary, cmd, work, expected=0):
    env = dict(os.environ, TMPDIR=str(work / "scratch"))
    env.pop("MINTX_VDB_LIBRARY", None)
    with (work / "stdout").open("wb") as out, (work / "stderr").open("wb") as err:
        start = time.perf_counter()
        with subprocess.Popen([binary, *cmd.split()], cwd=work, env=env,
                              stdout=out, stderr=err, stdin=subprocess.DEVNULL) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.perf_counter() - start
    if child.returncode != expected:
        raise RuntimeError(f"{cmd} exited {child.returncode}\n" + (work / "stderr").read_text())
    rss = usage.ru_maxrss / (1024 ** 2 if sys.platform == "darwin" else 1024)
    return elapsed, usage.ru_utime + usage.ru_stime, rss


def report(data):
    metrics = {key.encode() for key in co.TIMINGS} | {b"assembly_peak_rss_bytes", b"peak_rss_bytes"}
    rows = []
    for row in data.splitlines(keepends=True):
        key, sep, value = row.partition(b"\t")
        if key in metrics:
            if not sep or not value.rstrip(b"\r\n").isdigit():
                raise ValueError(f"Invalid resource row {row!r}")
            row = key + sep + b"*" + value[len(value.rstrip(b"\r\n")):]
        rows.append(row)
    return b"".join(rows)


def canonical(files):
    result = {}
    for path, data in files.items():
        if path in ("result.report.tsv", "catalog/assembly/report.tsv"):
            data = report(data)
        elif path.startswith("catalog/") and path.endswith(".json"):
            obj = co.semantic(path[len("catalog/"):], data)
            # A capped assembly also embeds its measured peak in both
            # JSON copies of the report. verify_catalog checks them first.
            if path == "catalog/summary.json":
                metrics = obj["assembly"]["report"]
            elif path == "catalog/assembly/stage.json":
                metrics = obj["body"]["result"]["report"]
            else:
                metrics = {}
            if "assembly_peak_rss_bytes" in metrics:
                metrics["assembly_peak_rss_bytes"] = "*"
            data = json.dumps(obj, sort_keys=True).encode()
        result[path] = data
    return result


def digest(files):
    h = hashlib.sha256()
    for name, data in sorted(files.items()):
        h.update(name.encode() + b"\0" + hashlib.sha256(data).digest())
    return h.hexdigest()


def verify_catalog(files, capped):
    summary = json.loads(files["catalog/summary.json"])
    if summary["resources"].keys() != {"peak_rss_bytes", "stage_total_us"}:
        raise ValueError("Unexpected summary resource fields")
    for stage, info in summary["stages"].items():
        for name, meta in info["outputs"].items():
            data = files[f"catalog/{stage}/{name}"]
            if meta != dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest()):
                raise ValueError(f"Invalid manifest for {stage}/{name}")
    for i in range(1, 4):
        for table in ("transcripts", "groups"):
            if not files[f"catalog/quant/{i:04d}.{table}.tsv"]:
                raise ValueError("Empty quantification table")
    record = json.loads(files["catalog/assembly/stage.json"])
    rows = dict(row.split(b"\t", 1) for row in files["catalog/assembly/report.tsv"].splitlines())
    for metrics in (summary["assembly"]["report"], record["body"]["result"]["report"]):
        peak = "assembly_peak_rss_bytes"
        if (peak in metrics) != capped or (peak.encode() in rows) != capped:
            raise ValueError("Unexpected peak RSS reporting policy")
        for key in co.TIMINGS | ({peak} if capped else set()):
            if metrics[key] != int(rows[key.encode()]):
                raise ValueError(f"Inconsistent assembly report for {key}")


def verify(case, work, reference):
    files = co.snapshot(work)
    if case in ("short", "bounded", "uncorrected"):
        expected = b"false" if case == "uncorrected" else b"true"
        if b"correction\t" + expected + b"\n" not in files["result.report.tsv"]:
            raise ValueError(f"Unexpected correction policy for {case}")
        for suffix in ("fa", "quant.tsv", "representatives.fa", "representative-map.tsv",
                       "component-confidence.tsv", "representative-quant.tsv"):
            if not files["result." + suffix]:
                raise ValueError(f"Empty assembly product {suffix}")
    if case in ("coassemble", "co-capped"):
        verify_catalog(files, case == "co-capped")
    else:
        if case == "bias" and b"sequence end 1=active" not in files["stderr"]:
            raise ValueError("Synthetic start bias was not detected")
        primary = "hits.tsv" if case == "native" else (
            "q.tsv" if case in ("quant", "bias", "quality", "long-quant") else "result.fa")
        if files[primary].count(b"\n") < 100:
            raise ValueError(f"Unexpectedly small {primary}")
    a, b = canonical(reference), canonical(files)
    if a.keys() != b.keys():
        raise ValueError(f"{case} file lists differ {a.keys() ^ b.keys()}")
    for path in sorted(a):
        if a[path] != b[path]:
            raise ValueError(f"{case} differs in {path}")
    return files


def measure(root, binaries, case, cmd, repeats):
    work = root / "work"
    reference = None
    resume = None
    measurements = [[], []]
    for pair in range(repeats + 1):
        for index in ((1, 0) if pair and pair % 2 == 0 else (0, 1)):
            (work / "scratch").mkdir(parents=True)
            values = execute(binaries[index], cmd, work)
            if reference is None:
                reference = co.snapshot(work)
            snapshot = verify(case, work, reference)
            if pair:
                measurements[index].append(values)
            if case in ("coassemble", "co-capped"):
                # Validate every checkpoint chain with the other binary, outside timing.
                execute(binaries[1 - index], cmd + " --resume", work)
                after = co.snapshot(work)
                streams = [after.pop(key) for key in ("stdout", "stderr")]
                if resume is None:
                    resume = streams
                if streams != resume:
                    raise ValueError("Different diagnostics on resume")
                del snapshot["stdout"], snapshot["stderr"]
                if snapshot != after:
                    raise ValueError("Resume modified the completed catalog")
            shutil.rmtree(work)
    result = []
    for metric in range(3):
        a, b = ([run[metric] for run in runs] for runs in measurements)
        result.extend([statistics.median(a), statistics.median(b)])
    vectors = [",".join(f"{x:.6f}" for x in series)
               for runs in measurements for series in zip(*runs)]
    print(case, *(f"{x:.6f}" for x in result), len(reference),
          digest(canonical(reference)), *vectors, sep="\t", flush=True)
    return result


def negative_controls(root, binaries):
    # Go beyond the sampling prefix. A late read error must leave the previous
    # result and the input intact. A retry on repaired input must succeed.
    with gzip.open(root / "1.fq.gz", "rb") as stream:
        prefix = b"".join(stream.readline() for _ in range(12000 * 4))
    work = root / "retry"
    cmd = "quant --transcripts ../targets.fa -1 bad.fq -o q.tsv -t 1"
    expected = None
    for binary in binaries:
        (work / "scratch").mkdir(parents=True)
        (work / "q.tsv").write_bytes(b"previous result\n")
        outputs = []
        for tail in (b"@bad\nACGT\n+\n!!!\n", b"@bad\nACGT\n+\n!!!\xff\n"):
            (work / "bad.fq").write_bytes(prefix + tail)
            execute(binary, cmd, work, expected=1)
            files = co.snapshot(work)
            outputs.append((files.pop("stdout"), files.pop("stderr")))
            if files != {"q.tsv": b"previous result\n", "bad.fq": prefix + tail}:
                raise ValueError("Read failure changed inputs, outputs or scratch")
        (work / "bad.fq").write_bytes(prefix)
        execute(binary, cmd, work)
        files = co.snapshot(work)
        if files["bad.fq"] != prefix or files["q.tsv"].count(b"\n") < 100:
            raise ValueError("Failed to recover on valid input")
        outputs.append(files)
        if expected is None:
            expected = outputs
        if outputs != expected:
            raise ValueError("Failure or retry results differ")
        shutil.rmtree(work)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "candidate"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--case", choices=list(workloads(1)), action="append")
    args = parser.parse_args()
    if args.repeats < 3 or args.threads < 1:
        parser.error("use at least three pairs and one thread")
    binaries = [p.resolve(strict=True) for p in (args.baseline, args.candidate)]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        cli_performance_fixtures.generate(root)
        negative_controls(root, binaries)
        print("case\twall_A\twall_B\tcpu_A\tcpu_B\tMiB_A\tMiB_B\tstreams\tsha256"
              "\twall_runs_A\tcpu_runs_A\tMiB_runs_A\twall_runs_B\tcpu_runs_B\tMiB_runs_B")
        results = [measure(root, binaries, name, cmd, args.repeats)
                   for name, cmd in workloads(args.threads).items()
                   if not args.case or name in args.case]
        totals = [sum(x) for x in list(zip(*results))[:4]]
        print("sum", *(f"{x:.6f}" for x in totals), sep="\t", file=sys.stderr)


if __name__ == "__main__":
    main()
