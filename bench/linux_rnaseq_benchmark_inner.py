#!/usr/bin/env python3
"""Container-side native benchmark observer; never measure the Docker client."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import threading
import time

SCHEMA_VERSION = 1
PRIMARY_MEMORY_METRIC = "gnu_time_max_rss_bytes"
PRIMARY_MEMORY_DEFINITION = (
    "Linux GNU time -v Maximum resident set size (kbytes), multiplied by 1024; "
    "rusage maximum RSS for the waited command/descendants, not the sum of "
    "simultaneous process-tree resident sets."
)
CGROUP_DEFINITION = (
    "cgroup-v2 memory.peak since this fresh container was created; includes "
    "observer, command descendants, charged file cache and kernel memory. "
    "This aggregate is secondary and is not process RSS."
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value: object) -> None:
    temporary = path.with_name(path.name + ".pending")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def parse_gnu_time(text: str) -> dict[str, object]:
    patterns = {
        "wall": r"^\s*Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)\s*$",
        "rss": r"^\s*Maximum resident set size \(kbytes\):\s*(\d+)\s*$",
        "exit": r"^\s*Exit status:\s*(\d+)\s*$",
    }
    matched = {}
    for name, expression in patterns.items():
        values = re.findall(expression, text, re.MULTILINE)
        if len(values) != 1:
            raise ValueError(f"GNU time requires exactly one {name} field")
        matched[name] = values[0]
    pieces = matched["wall"].split(":")
    if len(pieces) not in {2, 3}:
        raise ValueError("invalid GNU time wall clock")
    values = [float(piece) for piece in pieces]
    if any(not math.isfinite(value) or value < 0 for value in values):
        raise ValueError("non-finite or negative wall clock")
    if any(value != int(value) for value in values[:-1]) or values[-1] >= 60:
        raise ValueError("invalid GNU time clock components")
    if len(values) == 3 and values[1] >= 60:
        raise ValueError("invalid GNU time minute component")
    seconds = sum(value * 60 ** (len(values) - index - 1) for index, value in enumerate(values))
    terminated = re.search(r"Command terminated by signal (\d+)", text)
    return {
        "seconds": seconds,
        "peak_rss_bytes": int(matched["rss"]) * 1024,
        "gnu_time_exit_status": int(matched["exit"]),
        "terminated_by_signal": int(terminated.group(1)) if terminated else None,
    }


def parse_key_values(text: str) -> dict[str, int]:
    values = {}
    for line in text.splitlines():
        fields = line.split()
        if len(fields) != 2 or fields[0] in values:
            raise ValueError("invalid or duplicated cgroup key/value")
        value = int(fields[1])
        if value < 0:
            raise ValueError("negative cgroup value")
        values[fields[0]] = value
    return values


def cgroup_snapshot(directory: Path) -> dict[str, object]:
    names = ["memory.current", "memory.peak", "memory.max", "memory.swap.max",
             "memory.events", "memory.stat", "cpu.max"]
    raw = {name: (directory / name).read_text().strip() for name in names}
    for name in ["memory.current", "memory.peak"]:
        if not raw[name].isdigit():
            raise ValueError("numeric " + name + " required")
    cpu = raw["cpu.max"].split()
    if len(cpu) != 2 or cpu[0] == "max" or int(cpu[1]) <= 0:
        raise ValueError("bounded cgroup cpu.max required")
    events = parse_key_values(raw["memory.events"])
    if not {"oom", "oom_kill"}.issubset(events):
        raise ValueError("cgroup OOM event counters required")
    return {
        "raw": raw,
        "memory_current_bytes": int(raw["memory.current"]),
        "memory_peak_bytes": int(raw["memory.peak"]),
        "memory_max_bytes": int(raw["memory.max"]) if raw["memory.max"].isdigit() else None,
        "memory_swap_max_bytes": int(raw["memory.swap.max"]) if raw["memory.swap.max"].isdigit() else None,
        "cpu_quota": int(cpu[0]), "cpu_period": int(cpu[1]),
        "cpu_cap": int(cpu[0]) / int(cpu[1]),
        "events": events,
        "memory_stat": parse_key_values(raw["memory.stat"]),
    }


def validate_limits(snapshot: dict[str, object], request: dict[str, object]) -> None:
    if snapshot["memory_max_bytes"] != request["memory_limit_bytes"]:
        raise ValueError("actual cgroup RAM limit differs from requested limit")
    if snapshot["memory_swap_max_bytes"] != 0:
        raise ValueError("actual cgroup swap allowance must be zero")
    if snapshot["cpu_cap"] != request["cpu_cap"]:
        raise ValueError("actual cgroup CPU cap differs from requested cap")


def directory_bytes(directory: Path) -> int:
    total = 0
    for root, _, filenames in os.walk(directory, followlinks=False):
        for name in filenames:
            path = Path(root) / name
            try:
                if not path.is_symlink():
                    total += path.stat().st_size
            except FileNotFoundError:
                pass
    return total


def observe(request: dict[str, object], *, cgroup_root: Path = Path("/sys/fs/cgroup")) -> dict[str, object]:
    output = Path(str(request["result_directory"]))
    record = {
        "schema_version": SCHEMA_VERSION, "status": "observer_failed",
        "primary_memory_metric": PRIMARY_MEMORY_METRIC,
        "primary_memory_definition": PRIMARY_MEMORY_DEFINITION,
        "cgroup_memory_definition": CGROUP_DEFINITION,
        "image_id": request["image_id"], "source_tree_sha256": request["source_tree_sha256"],
        "configuration_sha256": request["configuration_sha256"],
        "started_at": datetime.now(timezone.utc).isoformat(),
    }
    stop = threading.Event()
    peak_work = [0]
    thread = None
    try:
        if sha256_file(Path(__file__).resolve()) != request["inner_script_sha256"]:
            raise ValueError("inner observer source SHA changed")
        manifest = json.loads(Path(str(request["image_source_manifest"])).read_text())
        if manifest["source_tree_sha256"] != request["source_tree_sha256"]:
            raise ValueError("image source does not match the frozen source")
        checked = []
        for item in request["verified_files"]:
            path = Path(item["path"])
            actual = sha256_file(path)
            if actual != item["sha256"]:
                raise ValueError("file SHA mismatch: " + str(path))
            checked.append({"path": str(path), "sha256": actual, "size": path.stat().st_size})
        record["verified_files"] = checked
        # Every tool hashes the same full inputs before timing, establishing the
        # declared warm-input-cache policy without timing host-side hash work.
        record["cache_policy"] = request["cache_policy"]
        before = cgroup_snapshot(cgroup_root)
        # Persist actual limits before launching the command. If the observer
        # itself is killed, the host keeps this evidence and marks the final
        # peak/events unknown rather than substituting Docker-client metrics.
        write_json(output / "cgroup-before.json", before)
        validate_limits(before, request)
        record["cgroup_before"] = before
        record["command"] = request["command"]
        tool_environment = request.get("tool_environment", {})
        if not isinstance(tool_environment, dict) or any(
                not isinstance(key, str) or not isinstance(value, str) for key, value in tool_environment.items()):
            raise ValueError("tool environment must map strings to strings")
        os.environ.update(tool_environment)
        record["tool_environment"] = tool_environment
        os.environ.update(LC_ALL="C", LANG="C", HOME=str(request["home_directory"]),
                          TMPDIR=str(request["temporary_directory"]))
        Path(str(request["temporary_directory"])).mkdir(exist_ok=True)
        Path(str(request["home_directory"])).mkdir(exist_ok=True)
        work = Path(str(request["working_directory"]))
        interval = float(request.get("work_size_poll_seconds", 5))
        if interval <= 0:
            raise ValueError("positive work-size sampling interval required")
        def monitor() -> None:
            while not stop.is_set():
                peak_work[0] = max(peak_work[0], directory_bytes(work))
                stop.wait(interval)
        thread = threading.Thread(target=monitor, daemon=True)
        thread.start()
        time_file = output / "gnu-time.txt"
        command = ["/usr/bin/time", "-v", "-o", str(time_file), "--", *request["command"]]
        timeout = float(request.get("timeout_seconds", 0))
        with (output / "tool.stdout.log").open("w") as stdout, (output / "tool.stderr.log").open("w") as stderr:
            start = time.monotonic()
            process = subprocess.Popen(command, stdout=stdout, stderr=stderr, cwd=work, start_new_session=True)
            timed_out = False
            try:
                returncode = process.wait(timeout=timeout if timeout > 0 else None)
            except subprocess.TimeoutExpired:
                timed_out = True
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    returncode = process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    returncode = process.wait()
            record["elapsed_monotonic_seconds_diagnostic"] = time.monotonic() - start
        stop.set()
        thread.join()
        peak_work[0] = max(peak_work[0], directory_bytes(work))
        after = cgroup_snapshot(cgroup_root)
        write_json(output / "cgroup-final.json", after)
        validate_limits(after, request)
        record["cgroup_after"] = after
        event_delta = {key: value - before["events"].get(key, 0) for key, value in after["events"].items()}
        if any(value < 0 for value in event_delta.values()):
            raise ValueError("cgroup event counter decreased")
        record.update(cgroup_event_delta=event_delta, peak_cgroup_memory_bytes=after["memory_peak_bytes"],
                      peak_work_bytes=peak_work[0], peak_work_is_sampled=True,
                      work_size_poll_seconds=interval, returncode=returncode, timed_out=timed_out)
        record.update(parse_gnu_time(time_file.read_text()))
        passed = (returncode == 0 and record["gnu_time_exit_status"] == 0
                  and record["terminated_by_signal"] is None and not timed_out
                  and event_delta.get("oom", 0) == 0 and event_delta.get("oom_kill", 0) == 0
                  and record["seconds"] > 0 and record["peak_rss_bytes"] > 0)
        record["status"] = "ok" if passed else "failed"
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    finally:
        stop.set()
        if thread is not None:
            thread.join()
        record["completed_at"] = datetime.now(timezone.utc).isoformat()
        write_json(output / "inner-result.json", record)
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True, type=Path)
    parser.add_argument("--request-sha256", required=True)
    args = parser.parse_args(argv)
    if sha256_file(args.request) != args.request_sha256:
        raise SystemExit("request SHA mismatch")
    result = observe(json.loads(args.request.read_text()))
    print(json.dumps({"status": result["status"], "result": str(args.request.parent / "inner-result.json")}))
    return 0 if result["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
