#!/usr/bin/env python3
"""Compare two MinTx builds on one input. Write one JSON result to stdout.

Inputs and executables must be regular files (or symlinks to them). They are
hashed once and reused for every run. Paths such as ./file are valid. Paths
ending in "/", "/." or "/.." are rejected. The report and hashed outputs
must also be regular files. Named pipes (FIFOs) are unsupported.

report.tsv must be UTF-8 with an optional leading BOM. Each row must contain
a unique field name and a nonempty value separated by one tab.

For replay, use effective_options for each build. The options list contains
only the flags shared by both builds.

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
import stat
import subprocess
import sys
import tempfile
import threading
import time

if __package__:
    from .assembly_options import explicit_outputs
    from .mintx_metrics import _file_path, _regular_input_opener, print_report_stdout
else:
    from assembly_options import explicit_outputs
    from mintx_metrics import _file_path, _regular_input_opener, print_report_stdout

STAGES = ("build", "simplify", "compact", "inference")
POLL_SECONDS = 0.05
MIB = 1024 * 1024


def _regular_file_stat(path: Path) -> os.stat_result:
    info = path.stat()
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"expected a regular file: {path}")
    return info


def sha256(path: Path) -> str:
    _regular_file_stat(path)
    digest = hashlib.sha256()
    with open(path, "rb", opener=_regular_input_opener) as source:
        for chunk in iter(lambda: source.read(MIB), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _file_identity(path: Path) -> tuple[int, ...]:
    info = _regular_file_stat(path)
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def _check_files(identities: dict[Path, tuple[int, ...]]) -> None:
    for path, expected in identities.items():
        try:
            current = _file_identity(path)
        except FileNotFoundError as error:
            raise ValueError(f"benchmark file removed: {path}") from error
        if current != expected:
            raise ValueError(f"benchmark file changed: {path}")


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
                try:
                    rss = resident_kib(proc.pid)
                except PermissionError:
                    print(f"warning: stopping RSS sampling for warmup PID {proc.pid} (permission denied)",
                          file=sys.stderr)
                    return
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


def _read_report(path: Path) -> tuple[dict[str, str], dict[str, int]]:
    _regular_file_stat(path)
    try:
        with open(path, encoding="utf-8-sig", opener=_regular_input_opener) as source:
            lines = source.read().splitlines()
    except UnicodeDecodeError as error:
        raise ValueError(f"{path}: {error}") from error
    report = {}
    times = {}
    for number, line in enumerate(lines, 1):
        where = f"{path.name} line {number}"
        field, separator, value = line.partition("\t")
        if not field or field != field.strip():
            raise ValueError(f"{where}: empty or whitespace-padded field name {field!r}")
        if not separator or "\t" in value or not value.strip():
            raise ValueError(f"{where}: expected one nonempty tab-separated value for {field!r}")
        if field in report or field in times:
            raise ValueError(f"{where}: duplicate field {field!r}")
        if not field.endswith("_ms"):
            report[field] = value
            continue
        if not value.isascii() or not value.isdecimal():
            raise ValueError(f"{where}: {field} must be a nonnegative integer, got {value!r}")
        try:
            times[field] = int(value)
        except ValueError as error:
            raise ValueError(f"{where}: {field}: {error}") from error

    missing = [name + "_ms" for name in STAGES if name + "_ms" not in times]
    if missing:
        raise ValueError(f"{path.name}: missing required timings: {', '.join(missing)}")
    return report, times


def run(binary: Path, arguments: list[str], warmup: bool) -> tuple[dict, dict]:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        metrics, samples = measure([str(binary), *arguments], root, warmup)
        report, times = _read_report(root / "report.tsv")
        metrics["times"] = times
        if warmup:
            metrics["sampled_stages"] = stage_peaks(samples, times)
        return metrics, {
            "sha256": {name: sha256(root / name) for name in ("transcripts.fa", "graph.gfa", "confidence.tsv")},
            "report": report,
        }


def compare(baseline: Path, candidate: Path, left: Path, right: Path | None, threads: int, order: str) -> dict:
    inputs = [left] if right is None else [left, right]
    binaries = {"A": baseline, "B": candidate}
    options = ["-t", str(threads), "-o", "transcripts.fa", "--gfa", "graph.gfa",
               "--report", "report.tsv", "--component-confidence", "confidence.tsv"]
    command = ["assemble", "-1", str(left)]
    if right is not None:
        command.extend(["-2", str(right)])
    identities = {path: _file_identity(path) for path in [*inputs, *binaries.values()]}
    result = {
        "platform": platform.platform(),
        "inputs": [sha256(path) for path in inputs],
        "binaries": {label: sha256(path) for label, path in binaries.items()},
        "options": options,
        "runs": [],
    }
    _check_files(identities)
    effective = {label: options + explicit_outputs(path) for label, path in binaries.items()}
    result["effective_options"] = effective
    for label in "ab" + order:
        warmup = label.islower()
        _check_files(identities)
        build = label.upper()
        metrics, outputs = run(binaries[build], command + effective[build], warmup)
        _check_files(identities)
        if outputs != result.setdefault("outputs", outputs):
            raise ValueError(f"output or non-timing report mismatch at run {len(result['runs']) + 1} ({label})")
        result["runs"].append(dict(build=build, warmup=warmup, **metrics))
        print(f"{label} {metrics['wall_s']:.3f}s {metrics['peak_kib']} KiB", file=sys.stderr, flush=True)
    return result


def _resolve_file(path: Path, *, executable: bool = False) -> Path:
    # Check the supplied path before resolving it so errors identify the argument.
    _regular_file_stat(path)
    if executable and not os.access(path, os.X_OK):
        raise PermissionError(f"file is not executable: {path}")
    return path.resolve()


def main(*, check_executables: bool = False):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=_file_path, required=True)
    parser.add_argument("--candidate", type=_file_path, required=True)
    parser.add_argument("-1", "--left", type=_file_path, required=True)
    parser.add_argument("-2", "--right", type=_file_path)
    parser.add_argument("-t", "--threads", type=int, default=4)
    parser.add_argument("--order", choices=("ABBA", "ABBABAAB"), default="ABBABAAB")
    args = parser.parse_args()
    if sys.platform not in ("linux", "darwin"):
        parser.error("resource measurements require Linux or macOS")
    if args.threads <= 0:
        parser.error("threads must be positive")
    result = compare(_resolve_file(args.baseline, executable=check_executables),
                     _resolve_file(args.candidate, executable=check_executables),
                     _resolve_file(args.left), _resolve_file(args.right) if args.right else None,
                     args.threads, args.order)
    print_report_stdout(json.dumps(result, indent=2))


if __name__ == "__main__":
    try:
        main(check_executables=True)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"{Path(sys.argv[0]).name}: error: {error}")
