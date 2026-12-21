#!/usr/bin/env python3
"""Compare two MinTx builds on one input. Write one JSON result to stdout.

Only warmups sample RSS. Stage membership is approximate: the four report
durations start after configuration checks, while sampling starts at launch.
Do not attribute startup, final selection or file publishing to a stage.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import threading
import time

STAGES = ("build", "simplify", "compact", "inference")
POLL_SECONDS = 0.05
MIB = 1024 * 1024


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(MIB), b""):
            digest.update(chunk)
    return digest.hexdigest()


def resident_kib(pid: int) -> int | None:
    if sys.platform == "darwin":
        result = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True)
        return int(result.stdout) if result.stdout.strip() else None
    try:
        for line in Path(f"/proc/{pid}/status").read_bytes().splitlines():
            if line.startswith(b"VmRSS:"):
                return int(line.split()[1])
    except (FileNotFoundError, ProcessLookupError):
        pass  # The child may already have exited.
    return None


def stage_peaks(samples: list[tuple[float, int]], times: dict[str, int]) -> dict:
    peaks = {}
    start = 0
    for name in STAGES:
        end = start + times[name + "_ms"]
        values = [rss for ms, rss in samples if start <= ms < end]
        peaks[name] = {"samples": len(values), "peak_kib": max(values, default=None)}
        start = end
    return peaks


def measure(command: list[str], cwd: Path, warmup: bool) -> tuple[dict, list]:
    samples = []
    stop = threading.Event()
    errors = []

    def sample():
        try:
            while not stop.wait(POLL_SECONDS):
                rss = resident_kib(proc.pid)
                if rss is not None:
                    samples.append(((time.monotonic() - start) * 1000, rss))
        except Exception as error:
            errors.append(error)

    start = time.monotonic()
    with subprocess.Popen(command, cwd=cwd, stdout=subprocess.DEVNULL) as proc:
        if warmup:
            thread = threading.Thread(target=sample)
            thread.start()
        try:
            _, status, usage = os.wait4(proc.pid, 0)
            elapsed = time.monotonic() - start
            proc.returncode = os.waitstatus_to_exitcode(status)
        finally:
            stop.set()
            if warmup:
                thread.join()
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, command)
    if errors:
        raise errors[0]
    return {
        "wall_s": elapsed,
        "cpu_s": usage.ru_utime + usage.ru_stime,
        "peak_kib": usage.ru_maxrss // (1024 if sys.platform == "darwin" else 1),
    }, samples


def run(binary: Path, arguments: list[str], warmup: bool) -> tuple[dict, dict]:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        metrics, samples = measure([str(binary), *arguments], root, warmup)
        report = dict(line.split("\t", 1) for line in (root / "report.tsv").read_text().splitlines())
        times = {k: int(v) for k, v in report.items() if k.endswith("_ms")}
        metrics["times"] = times
        if warmup:
            metrics["sampled_stages"] = stage_peaks(samples, times)
        return metrics, {
            "sha256": {name: sha256(root / name) for name in ("transcripts.fa", "graph.gfa", "confidence.tsv")},
            "report": {k: v for k, v in report.items() if k not in times},
        }


def compare(baseline: Path, candidate: Path, left: Path, right: Path | None, threads: int, order: str) -> dict:
    inputs = [left] if right is None else [left, right]
    binaries = {"A": baseline, "B": candidate}
    options = ["-t", str(threads), "-o", "transcripts.fa", "--gfa", "graph.gfa",
               "--report", "report.tsv", "--component-confidence", "confidence.tsv"]
    command = ["assemble", "-1", str(left)]
    if right is not None:
        command.extend(["-2", str(right)])
    result = {
        "platform": platform.platform(),
        "inputs": [sha256(path) for path in inputs],
        "binaries": {label: sha256(path) for label, path in binaries.items()},
        "options": options,
        "runs": [],
    }
    for label in "ab" + order:
        warmup = label.islower()
        metrics, outputs = run(binaries[label.upper()], command + options, warmup)
        if outputs != result.setdefault("outputs", outputs):
            raise ValueError(f"output or non-timing report mismatch at run {len(result['runs']) + 1} ({label})")
        result["runs"].append(dict(build=label.upper(), warmup=warmup, **metrics))
        print(f"{label} {metrics['wall_s']:.3f}s {metrics['peak_kib']} KiB", file=sys.stderr, flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("-1", "--left", type=Path, required=True)
    parser.add_argument("-2", "--right", type=Path)
    parser.add_argument("-t", "--threads", type=int, default=4)
    parser.add_argument("--order", choices=("ABBA", "ABBABAAB"), default="ABBABAAB")
    args = parser.parse_args()
    if sys.platform not in ("linux", "darwin"):
        parser.error("resource measurements require Linux or macOS")
    if args.threads <= 0:
        parser.error("threads must be positive")
    result = compare(args.baseline.resolve(), args.candidate.resolve(), args.left.resolve(),
                     args.right.resolve() if args.right else None, args.threads, args.order)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
