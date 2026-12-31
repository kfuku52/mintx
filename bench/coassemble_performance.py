"""Offline end-to-end comparison for MinTx workflow coassemble (Python 3.9+)."""

import argparse
import gzip
import hashlib
import json
import os
import random
import statistics
import subprocess
import sys
import tempfile
import time
from contextlib import ExitStack
from pathlib import Path

LENGTH = 120
RUNS = 2


def generate(root, fragments):
    rng = random.Random(3702)
    transcripts = ["".join(rng.choices("ACGT", k=1200)) for _ in range(144)]
    complement = str.maketrans("ACGT", "TGCA")
    libraries = []
    for i, tissue in enumerate(("leaf", "root", "flower")):
        paired = i != 0
        runs = []
        for j in range(RUNS):
            name = f"{tissue}{j}"
            run = dict(id=name, taxid=3702, source="fastq", left=name + ".fq.gz")
            if paired:
                if j:
                    run["interleaved"] = True
                else:
                    run["right"] = name + "_2.fq.gz"
            runs.append(run)
            # Split and interleaved pairs use the same inward-facing geometry.
            with ExitStack() as stack:
                def writer(key):
                    stream = gzip.GzipFile(root / run[key], "wb", compresslevel=3, mtime=0)
                    return stack.enter_context(stream)

                left = writer("left")
                right = writer("right") if "right" in run else left
                for n in range(fragments):
                    tx = transcripts[rng.randrange(144) if n % 3 else i * 48 + rng.randrange(48)]
                    span = rng.randrange(190, 321) if paired else LENGTH
                    start = rng.randrange(len(tx) - span + 1)
                    insert = tx[start:start + span]
                    quality = "I" * LENGTH if n % 23 else "I" * (LENGTH - 6) + "######"
                    read_id = f"@plant:{name}:{n}"
                    left.write(f"{read_id}/1\n{insert[:LENGTH]}\n+\n{quality}\n".encode())
                    if paired:
                        mate = insert[-LENGTH:].translate(complement)[::-1]
                        right.write(f"{read_id}/2\n{mate}\n+\n{quality}\n".encode())
        libraries.append(dict(sample="plant-" + tissue, tissue=tissue, library=tissue,
                              library_type="bulk-rna", taxid=3702, layout="PE" if paired else "SE",
                              orientation=("reverse", "forward", "unstranded")[i],
                              trim=("auto", "on", "off")[i], runs=runs))
    for capped in (False, True):
        for lib in libraries:
            bases = fragments * RUNS * LENGTH * (2 if lib["layout"] == "PE" else 1)
            lib["input_bases"] = bases // 3 + 1 if capped else 0
        plan = dict(schema=1, species="Arabidopsis thaliana", taxid=3702, libraries=libraries)
        (root / ("bounded.json" if capped else "full.json")).write_text(json.dumps(plan))


def execute(binary, plan, output, threads, quant, resume=False):
    cmd = [binary, "workflow", "coassemble", "--plan", plan, "-o", output, "-t", str(threads)]
    if quant:
        cmd.append("--quant")
    if resume:
        cmd.append("--resume")
    env = dict(os.environ, TMPDIR=str(plan.parent))
    env.pop("MINTX_VDB_LIBRARY", None)
    start = time.perf_counter()
    log = plan.parent / "last.log"
    with log.open("wb") as stderr, subprocess.Popen(
        cmd, cwd=plan.parent, env=env, stdout=subprocess.DEVNULL, stderr=stderr
    ) as process:
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
    elapsed = time.perf_counter() - start
    if process.returncode:
        raise RuntimeError(f"{cmd} exited {process.returncode}\n" + log.read_text())
    rss = usage.ru_maxrss / (1024 ** 2 if sys.platform == "darwin" else 1024)
    return elapsed, rss, usage.ru_utime + usage.ru_stime


TIMINGS = {"build_ms", "simplify_ms", "compact_ms", "inference_ms", "total_ms"}


def normalize_stage(stage):
    stage.pop("elapsed_us")
    stage.pop("process_peak_rss_bytes")
    if stage["name"] != "assembly":
        stage.pop("previous")  # depends on the previous stage's time and peak
    else:
        stage["outputs"].pop("report.tsv")  # verified against the actual file below


def semantic(name, data):
    if name == "assembly/report.tsv":
        return [row for row in data.splitlines(keepends=True)
                if row.split(b"\t", 1)[0].decode() not in TIMINGS]
    if not name.endswith(".json"):
        return data
    obj = json.loads(data)
    if name == "summary.json":
        obj.pop("resources")
        obj["validation"].pop("checkpoints_sha256")
        for stage in obj["stages"].values():
            normalize_stage(stage)
        report = obj["assembly"]["report"]
    elif name.endswith("/stage.json"):
        obj.pop("sha256")
        normalize_stage(obj["body"])
        if name != "assembly/stage.json":
            return obj
        report = obj["body"]["result"]["report"]
    else:
        return obj
    for key in TIMINGS:
        report.pop(key)
    return obj


def snapshot(output):
    return {p.relative_to(output).as_posix(): p.read_bytes()
            for p in output.rglob("*") if p.is_file()}


def compare(a, b, quant):
    if a.keys() != b.keys():
        raise ValueError(f"File lists differ {a.keys() ^ b.keys()}")
    for files in a, b:
        summary = json.loads(files["summary.json"])
        for stage, info in summary["stages"].items():
            for name, meta in info["outputs"].items():
                data = files[stage + "/" + name]
                if meta != dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest()):
                    raise ValueError(f"Invalid manifest for {stage}/{name}")
        if quant:
            for i in range(1, 4):
                for table in ("transcripts", "groups"):
                    if not files[f"quant/{i:04d}.{table}.tsv"]:
                        raise ValueError("Empty quantification table")
    for name in sorted(a):
        left, right = semantic(name, a[name]), semantic(name, b[name])
        if name.endswith(".json"):
            left = json.dumps(left, sort_keys=True)
            right = json.dumps(right, sort_keys=True)
        if left != right:
            raise ValueError(f"Results differ in {name}")


def measure(args, root, mode, quant):
    plan = root / (mode + ".json")
    binaries = (args.baseline, args.candidate)
    rows = {"fresh": [[], []], "resume": [[], []]}
    for trial in range(args.repeats + 1):
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            outputs = [Path(tmp) / name for name in ("baseline", "candidate")]
            order = (1, 0) if trial % 2 else (0, 1)
            for i in order:
                result = execute(binaries[i], plan, outputs[i], args.threads, quant)
                if trial:
                    rows["fresh"][i].append(result)
            a, b = map(snapshot, outputs)
            compare(a, b, quant)
            # Both executables verify the same pre-change catalog, in place.
            for i in order:
                result = execute(binaries[i], plan, outputs[0], args.threads, quant, True)
                if snapshot(outputs[0]) != a:
                    raise ValueError("Resume changed the saved catalog")
                if trial:
                    rows["resume"][i].append(result)
    for action, pair in rows.items():
        (old, old_rss, old_cpu), (new, new_rss, new_cpu) = (
            map(statistics.median, zip(*values)) for values in pair
        )
        print(f"{mode:7} quant={int(quant)} {action:6} {old:.4f} -> {new:.4f} s "
              f"({100 * (new / old - 1):+.1f}%)  {old_rss:.2f} -> {new_rss:.2f} MiB  "
              f"CPU {old_cpu:.4f} -> {new_cpu:.4f} s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--fragments", type=int, default=36000, help="fragments per run")
    args = parser.parse_args()
    args.baseline = args.baseline.resolve(strict=True)
    args.candidate = args.candidate.resolve(strict=True)
    if sys.platform not in ("linux", "darwin"):
        parser.error("peak RSS measurement requires Linux or macOS")
    if min(args.repeats, args.threads, args.fragments) < 1:
        parser.error("counts must be positive")
    with tempfile.TemporaryDirectory(prefix="mintx-bench-") as tmp:
        root = Path(tmp).resolve()
        generate(root, args.fragments)
        print(f"{args.fragments} fragments/run, -t {args.threads}, medians of {args.repeats} after warmup")
        for mode in ("full", "bounded"):
            for quant in (False, True):
                measure(args, root, mode, quant)
        print("File and metadata comparisons passed. Pre-change resumes preserved all files.")


if __name__ == "__main__":
    main()
