"""Compare two locked release builds on the included million-pair FASTQs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import stat
from statistics import median
import subprocess
import sys
import tempfile
import threading
import time

if __package__:
    from .compare_mintx_stages import _check_files, _file_identity, sha256
    from .mintx_metrics import _file_path
else:
    from compare_mintx_stages import _check_files, _file_identity, sha256
    from mintx_metrics import _file_path

SAMPLES = {
    "DRR016127": "real-rnaseq-drr016127-1m-20260720/data/DRR016127.seed20260720.n1m_{}.fq.gz",
    "SRR27930027": "dec19-isoforms/fly150/reads_{}.fq.gz",
}
OUTPUT = "sample.fa"
OPTIONS = {
    "--representatives": "sample.representatives.fa",
    "--representative-map": "sample.representative-map.tsv",
    "--quant-out": "sample.quant.tsv",
    "--representative-quant": "sample.representative-quant.tsv",
    "--component-confidence": "sample.component-confidence.tsv",
    "--report": "sample.report.tsv",
}
ARMS = ["old_minimal", "old_explicit", "new_default", "new_minimal"]
TIMES = {"build_ms", "simplify_ms", "compact_ms", "inference_ms", "total_ms"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def stable_report(data):
    fields, stable, times = {}, bytearray(), {}
    for line in data.splitlines(keepends=True):
        key, value = line.decode().rstrip("\n").split("\t")
        if key in fields:
            raise ValueError(f"duplicate report field {key}")
        fields[key] = value
        if key in TIMES:
            times[key] = int(value)
        else:
            stable.extend(line)
    if (times.keys() != TIMES or min(times.values()) < 0 or
            fields["threads"] != "4" or fields["input_records"] != "2000000" or
            not int(fields["output_records"]) or not int(fields["representative_records"])):
        raise ValueError("unexpected report, thread count or input size")
    return bytes(stable), times, fields


def measure(argv, root, scratch):
    peak = 0
    stop = threading.Event()
    errors = []

    def sample():
        nonlocal peak
        try:
            while not stop.wait(0.01):
                size = 0
                for path in scratch.rglob("*"):
                    try:
                        if path.is_file():
                            size += path.stat().st_size
                    except FileNotFoundError:
                        pass  # short-lived scratch file
                peak = max(peak, size)
        except OSError as exc:
            errors.append(exc)

    monitor = threading.Thread(target=sample)
    monitor.start()
    try:
        with (root / "stderr").open("wb") as log:
            start = time.perf_counter()
            with subprocess.Popen(argv, cwd=root, stderr=log,
                                  env=dict(os.environ, TMPDIR=str(scratch))) as child:
                _, status, usage = os.wait4(child.pid, 0)
                elapsed = time.perf_counter() - start
                child.returncode = os.waitstatus_to_exitcode(status)
                if child.returncode:
                    raise subprocess.CalledProcessError(child.returncode, argv,
                                                        stderr=(root / "stderr").read_bytes())
    finally:
        stop.set()
        monitor.join()
    if errors:
        raise errors[0]
    rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    return dict(wall_s=round(elapsed, 6), cpu_s=round(usage.ru_utime + usage.ru_stime, 6),
                rss_bytes=rss, scratch_peak_bytes=peak)


def trial(binary, arm, mates, tmp):
    full = arm in ("old_explicit", "new_default")
    with tempfile.TemporaryDirectory(dir=tmp) as folder:
        root = Path(folder).resolve()
        scratch = root / "scratch"
        scratch.mkdir()
        argv = [binary, "assemble", "-t", "4", "-1", mates[0], "-2", mates[1],
                "--scratch-dir", scratch, "-o", OUTPUT]
        if arm == "old_explicit":
            for flag, path in OPTIONS.items():
                argv.extend([flag, path])
        if arm == "new_minimal":
            argv.append("--no-default-outputs")
        run = measure(argv, root, scratch)
        names = [OUTPUT] + (list(OPTIONS.values()) if full else [])
        if (set(p.name for p in root.iterdir()) != {*names, "stderr", "scratch"}
                or any(scratch.iterdir())):
            raise ValueError(f"{arm} unexpected files or scratch leak")
        files = {name: (root / name).read_bytes() for name in names}
        run["output_bytes"] = sum(map(len, files.values()))
        stderr = (root / "stderr").read_bytes()
        if b"warning:" in stderr:
            raise ValueError(f"{arm} emitted a warning: {stderr!r}")
        facts = {}
        if full:
            report = OPTIONS["--report"]
            run["report_sha256"] = sha(files[report])
            files[report], times, fields = stable_report(files[report])
            run["assembly_ms"] = times["total_ms"]
            run["wall_minus_assembly_s"] = round(run["wall_s"] - times["total_ms"] / 1000, 6)
            assignments = re.findall(rb"mintx quant: (\d+) of (\d+) fragments assigned, (\d+) EM iterations", stderr)
            if len(assignments) != 1 or int(assignments[0][1]) != 1_000_000:
                raise ValueError("expected exactly one million-fragment fit")
            assigned, fragments, steps = map(int, assignments[0])
            facts.update(assigned=assigned, pairs=fragments, em_iterations=steps,
                         transcripts=int(fields["output_records"]),
                         representatives=int(fields["representative_records"]),
                         report_scratch_bytes={k: int(v) for k, v in fields.items()
                                               if k.endswith("_scratch_bytes")})
        files["stderr"] = stderr
        # Bundle hashes point to the per-file SHA-256 manifest. Only the
        # five timer lines have been removed, preserving order and newlines.
        hashes = {name: sha(data) for name, data in files.items()}
        run["manifest"] = sha(json.dumps(hashes, sort_keys=True).encode())
        return run, hashes, facts, files


def compare(binaries, mates, repeats, tmp, offset, identities):
    manifests, references, runs = {}, {}, []
    facts = {}
    for iteration in range(repeats + 1):
        first = (offset + iteration - 1) % len(ARMS)
        for arm in ARMS[first:] + ARMS[:first]:
            binary = binaries[arm.split("_")[0]]
            _check_files(identities)
            row, hashes, details, files = trial(binary, arm, mates, tmp)
            _check_files(identities)
            for name, data in files.items():
                key = (name, bool(details)) if name == "stderr" else name
                if data != references.setdefault(key, data):
                    raise ValueError(f"{arm} repeat {iteration} changed {name}")
            facts.update(details)
            manifests[row["manifest"]] = hashes
            runs.append(dict(repeat=iteration, arm=arm, **row))
            print(mates[0].name, iteration, arm, row["wall_s"], flush=True)
    metrics = ["wall_s", "cpu_s", "rss_bytes", "scratch_peak_bytes", "output_bytes",
               "assembly_ms", "wall_minus_assembly_s"]
    medians = {}
    for arm in ARMS:
        rows = [row for row in runs if row["arm"] == arm and row["repeat"]]
        medians[arm] = {k: median(r[k] for r in rows) for k in metrics if k in rows[0]}
    return dict(**facts, manifests=manifests, medians=medians, runs=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    parser.add_argument("output", type=_file_path)
    parser.add_argument("--work", type=Path, default=Path("work"))
    parser.add_argument("--tmp", type=Path)
    parser.add_argument("--repeats", type=int, default=4)
    args = parser.parse_args()
    if args.repeats < 3:
        parser.error("at least three measured repeats required")
    binaries = dict(old=args.old.resolve(strict=True), new=args.new.resolve(strict=True))
    samples = {name: [(args.work / pattern.format(side)).resolve(strict=True) for side in (1, 2)]
               for name, pattern in SAMPLES.items()}
    inputs = [*binaries.values(), *(path for mates in samples.values() for path in mates)]
    output = args.output.parent.resolve(strict=True) / args.output.name

    def check_output():
        try:
            entry = output.lstat()
        except FileNotFoundError:
            return
        if not stat.S_ISREG(entry.st_mode):
            parser.error(f"evidence destination must be a regular file, not a link or special file: {output}")
        if any(os.path.samestat(entry, path.stat()) for path in inputs):
            parser.error(f"evidence destination aliases a binary or FASTQ: {output}")

    check_output()
    # Bind every trial to the same two builds and all four compressed mates.
    identities = {path: _file_identity(path) for path in inputs}
    hashes = {path: sha256(path) for path in identities}
    _check_files(identities)
    results = dict(system=platform.system(), release=platform.release(), machine=platform.machine(),
                   python=platform.python_version(), threads=4, warmup_repeat=0,
                   binary_sha256={k: hashes[p] for k, p in binaries.items()}, samples={})
    for offset, (sample, mates) in enumerate(samples.items()):
        measurements = compare(binaries, mates, args.repeats, args.tmp, offset, identities)
        results["samples"][sample] = dict(mates_sha256=[hashes[p] for p in mates], **measurements)
    # Replace the directory entry atomically. Never open a late link for writing.
    with tempfile.TemporaryDirectory(dir=output.parent) as folder:
        staged = Path(folder) / "evidence.json"
        staged.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
        check_output()
        _check_files(identities)
        staged.replace(output)


if __name__ == "__main__":
    main()
