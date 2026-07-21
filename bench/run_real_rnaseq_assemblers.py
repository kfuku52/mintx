#!/usr/bin/env python3
"""Run real-RNA-seq assemblers sequentially with bounded disk use.

Each tool gets an isolated working directory.  The final FASTA and small
diagnostic files are retained, while bulky intermediates are removed after a
successful run.  Wall time, maximum RSS (from macOS ``time -l``), and peak
working-directory size are recorded under the benchmark root.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shlex
import shutil
import subprocess
import threading
import time
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ToolSpec:
    name: str
    command: list[str]
    assembly_candidates: tuple[Path, ...]
    version_command: list[str]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--mintx-bin", required=True, type=Path)
    parser.add_argument(
        "--tools",
        default="mintx-standard,mintx-compact,rnaspades,rnabloom,translig,trinity",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--memory-gb", type=int, default=32)
    parser.add_argument("--timeout-minutes", type=float, default=0.0)
    parser.add_argument("--min-free-gb", type=float, default=8.0)
    parser.add_argument("--translig-bin", type=Path)
    parser.add_argument("--keep-work", action="store_true")
    parser.add_argument("--keep-failed-work", action="store_true")
    args = parser.parse_args()

    root = args.root.resolve()
    left = args.left.resolve()
    right = args.right.resolve()
    mintx_bin = args.mintx_bin.resolve()
    repo = Path(__file__).resolve().parents[1]
    env_bin = Path("/opt/benchmark/user/miniforge3/envs/mintx-bench/bin")
    base_bin = Path("/opt/benchmark/user/miniforge3/bin")
    translig_bin = args.translig_bin.resolve() if args.translig_bin else None

    for path in (left, right, mintx_bin):
        if not path.exists():
            raise SystemExit(f"missing required input: {path}")

    selected = [part.strip() for part in args.tools.split(",") if part.strip()]
    allowed = {
        "mintx-standard",
        "mintx-compact",
        "rnaspades",
        "rnabloom",
        "translig",
        "trinity",
    }
    unknown = set(selected) - allowed
    if unknown:
        raise SystemExit(f"unknown tools: {', '.join(sorted(unknown))}")

    work_root = root / "tmp" / "assembler-work"
    assembly_root = root / "assemblies"
    log_root = root / "logs" / "assemblers"
    artifact_root = root / "metrics" / "tool-artifacts"
    metadata_root = root / "metadata"
    for path in (work_root, assembly_root, log_root, artifact_root, metadata_root):
        path.mkdir(parents=True, exist_ok=True)

    specs = build_specs(
        selected=selected,
        repo=repo,
        env_bin=env_bin,
        left=left,
        right=right,
        mintx_bin=mintx_bin,
        work_root=work_root,
        threads=max(1, args.threads),
        memory_gb=max(1, args.memory_gb),
        translig_bin=translig_bin,
    )

    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([str(env_bin), str(base_bin), env.get("PATH", "")])
    env["PYTHONNOUSERSITE"] = "1"
    resource_path = root / "metrics" / "assembler_resources.tsv"
    rows = read_rows(resource_path)
    timeout_seconds = args.timeout_minutes * 60.0 if args.timeout_minutes > 0 else None

    for spec in specs:
        if any(
            row.get("tool") == spec.name
            and row.get("status") == "ok"
            and Path(str(row.get("assembly", ""))).exists()
            for row in rows
        ):
            print(f"[{spec.name}] already complete; skipping", flush=True)
            continue
        free_bytes = shutil.disk_usage(root).free
        if free_bytes < args.min_free_gb * 1_000_000_000:
            print(
                f"[{spec.name}] stopped: only {free_bytes / 1e9:.2f} GB free",
                flush=True,
            )
            break
        tool_work = work_root / spec.name
        if tool_work.exists():
            shutil.rmtree(tool_work)
        tool_work.mkdir(parents=True)
        log_path = log_root / f"{spec.name}.log"
        print(f"[{spec.name}] starting", flush=True)
        version = probe_version(spec.version_command, env)
        started = time.time()
        result = run_timed(
            command=spec.command,
            # The TransLiG container wrapper mounts the current working tree
            # and therefore needs repository-relative inputs and outputs to
            # remain inside that mount, just like the other wrappers.
            cwd=repo,
            log_path=log_path,
            monitored_dir=tool_work,
            env=env,
            timeout_seconds=timeout_seconds,
        )
        finished = time.time()
        assembly = first_existing(spec.assembly_candidates)
        status = "ok" if result["returncode"] == 0 and assembly is not None else "failed"
        if result["timed_out"]:
            status = "timeout"

        retained = ""
        if assembly is not None:
            retained_path = assembly_root / f"{spec.name}.fa"
            shutil.copy2(assembly, retained_path)
            retained = str(retained_path)
            retain_small_artifacts(tool_work, artifact_root / spec.name)

        rows.append(
            {
                "tool": spec.name,
                "status": status,
                "returncode": result["returncode"],
                "seconds": f"{result['seconds']:.3f}",
                "peak_rss_bytes": result["peak_rss_bytes"] or "",
                "peak_work_bytes": result["peak_work_bytes"],
                "assembly": retained,
                "version": version,
                "started_epoch": f"{started:.3f}",
                "finished_epoch": f"{finished:.3f}",
                "command": shlex.join(spec.command),
                "log": str(log_path),
            }
        )
        write_rows(resource_path, rows)
        (metadata_root / "assembler_commands.json").write_text(
            json.dumps(rows, indent=2, ensure_ascii=False) + "\n"
        )
        print(
            f"[{spec.name}] {status}; {result['seconds']:.1f}s; "
            f"peak work {result['peak_work_bytes'] / 1e9:.2f} GB",
            flush=True,
        )

        retain = args.keep_work or (status != "ok" and args.keep_failed_work)
        if not retain:
            shutil.rmtree(tool_work, ignore_errors=True)

    completed = {
        str(row.get("tool"))
        for row in rows
        if row.get("status") == "ok" and Path(str(row.get("assembly", ""))).exists()
    }
    return 0 if set(selected).issubset(completed) else 1


def build_specs(
    *,
    selected: list[str],
    repo: Path,
    env_bin: Path,
    left: Path,
    right: Path,
    mintx_bin: Path,
    work_root: Path,
    threads: int,
    memory_gb: int,
    translig_bin: Path | None,
) -> list[ToolSpec]:
    specs: dict[str, ToolSpec] = {}
    for profile in ("standard", "compact"):
        name = f"mintx-{profile}"
        out = work_root / name
        specs[name] = ToolSpec(
            name=name,
            command=[
                "python3",
                str(repo / "bench" / "run_mintx_multik.py"),
                "--left",
                str(left),
                "--right",
                str(right),
                "--outdir",
                str(out),
                "--mintx-bin",
                str(mintx_bin),
                "--k-values",
                "19,21,25,31",
                "--min-count",
                "4",
                "--min-len",
                "200",
                "--counter",
                "bucket",
                "--buckets",
                "256",
                "--revcomp-right",
                "--read-rescue-output-profile",
                profile,
            ],
            assembly_candidates=(out / "mintx_multik.fa",),
            version_command=[str(mintx_bin), "--version"],
        )

    out = work_root / "rnaspades" / "run"
    specs["rnaspades"] = ToolSpec(
        name="rnaspades",
        command=[
            str(env_bin / "rnaspades.py"),
            "-1",
            str(left),
            "-2",
            str(right),
            "-t",
            str(threads),
            "-m",
            str(memory_gb),
            "-o",
            str(out),
        ],
        assembly_candidates=(
            out / "transcripts.fasta",
            out / "hard_filtered_transcripts.fasta",
        ),
        version_command=[str(env_bin / "rnaspades.py"), "--version"],
    )

    out = work_root / "rnabloom" / "run"
    specs["rnabloom"] = ToolSpec(
        name="rnabloom",
        command=[
            str(env_bin / "rnabloom"),
            "-left",
            str(left),
            "-right",
            str(right),
            "-revcomp-right",
            "-t",
            str(threads),
            "-outdir",
            str(out),
        ],
        assembly_candidates=(
            out / "rnabloom.transcripts.fa",
            out / "transcripts.fa",
            out / "assembly.fa",
        ),
        version_command=[str(env_bin / "rnabloom"), "--version"],
    )

    out = work_root / "trinity" / "trinity_out"
    specs["trinity"] = ToolSpec(
        name="trinity",
        command=[
            str(env_bin / "Trinity"),
            "--seqType",
            "fq",
            "--left",
            str(left),
            "--right",
            str(right),
            "--CPU",
            str(threads),
            "--max_memory",
            f"{memory_gb}G",
            "--no_salmon",
            "--output",
            str(out),
        ],
        assembly_candidates=(
            out.parent / "trinity_out.Trinity.fasta",
            out / "Trinity.fasta",
        ),
        version_command=[str(env_bin / "Trinity"), "--version"],
    )

    if translig_bin is not None:
        out = work_root / "translig" / "output"
        specs["translig"] = ToolSpec(
            name="translig",
            command=[
                str(translig_bin),
                "-s",
                "fq",
                "-p",
                "pair",
                "-l",
                str(left),
                "-r",
                str(right),
                "-o",
                str(out),
                "-t",
                "200",
                "-k",
                "31",
            ],
            assembly_candidates=(out / "TransLiG.fa",),
            version_command=[str(translig_bin), "-v"],
        )
    elif "translig" in selected:
        raise SystemExit("--translig-bin is required when translig is selected")

    return [specs[name] for name in selected]


def probe_version(command: list[str], env: dict[str, str]) -> str:
    try:
        proc = subprocess.run(
            command,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=20,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return str(exc)
    return " ".join(proc.stdout.split())[:500]


def run_timed(
    *,
    command: list[str],
    cwd: Path,
    log_path: Path,
    monitored_dir: Path,
    env: dict[str, str],
    timeout_seconds: float | None,
) -> dict[str, object]:
    timed_command = ["/usr/bin/time", "-l", *command]
    stop = threading.Event()
    peak_work_bytes = 0

    def monitor() -> None:
        nonlocal peak_work_bytes
        while not stop.wait(1.0):
            peak_work_bytes = max(peak_work_bytes, directory_bytes(monitored_dir))

    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    start = time.perf_counter()
    timed_out = False
    with log_path.open("w") as handle:
        handle.write("$ " + shlex.join(timed_command) + "\n")
        handle.flush()
        proc = subprocess.Popen(
            timed_command,
            cwd=cwd,
            env=env,
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
            start_new_session=True,
        )
        try:
            returncode = proc.wait(timeout=timeout_seconds)
        except subprocess.TimeoutExpired:
            timed_out = True
            os.killpg(proc.pid, 15)
            try:
                returncode = proc.wait(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, 9)
                returncode = proc.wait()
    seconds = time.perf_counter() - start
    stop.set()
    thread.join(timeout=2)
    peak_work_bytes = max(peak_work_bytes, directory_bytes(monitored_dir))
    text = log_path.read_text(errors="replace")
    match = re.findall(r"^\s*(\d+)\s+maximum resident set size\s*$", text, re.MULTILINE)
    return {
        "returncode": returncode,
        "seconds": seconds,
        "timed_out": timed_out,
        "peak_rss_bytes": match[-1] if match else None,
        "peak_work_bytes": peak_work_bytes,
    }


def directory_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    try:
        proc = subprocess.run(
            ["du", "-sk", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=20,
        )
        return int(proc.stdout.split()[0]) * 1024 if proc.returncode == 0 else 0
    except (OSError, ValueError, subprocess.TimeoutExpired, IndexError):
        return 0


def first_existing(paths: tuple[Path, ...]) -> Path | None:
    for path in paths:
        if path.exists() and path.stat().st_size > 0:
            return path
    return None


def retain_small_artifacts(work: Path, destination: Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    suffixes = {".tsv", ".json", ".log", ".txt"}
    for source in work.rglob("*"):
        if not source.is_file() or source.suffix.lower() not in suffixes:
            continue
        if source.stat().st_size > 10_000_000:
            continue
        relative = source.relative_to(work)
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_rows(path: Path) -> list[dict[str, object]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    raise SystemExit(main())
