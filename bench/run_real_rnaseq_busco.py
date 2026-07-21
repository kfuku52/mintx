#!/usr/bin/env python3
"""Run one fixed BUSCO lineage over retained real-RNA-seq assemblies."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shlex
import shutil
import subprocess
import time
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--lineage", required=True, type=Path)
    parser.add_argument("--busco", default="/opt/benchmark/user/miniforge3/bin/busco")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--tools", default="")
    parser.add_argument(
        "--prune-work",
        action="store_true",
        help="retain BUSCO summaries/tables but remove regenerable per-run work directories",
    )
    args = parser.parse_args()

    root = args.root.resolve()
    lineage = args.lineage.resolve()
    if not lineage.is_dir():
        raise SystemExit(f"lineage directory not found: {lineage}")
    selected = {part.strip() for part in args.tools.split(",") if part.strip()}
    assemblies = [
        path.resolve()
        for path in sorted((root / "assemblies").glob("*.fa"))
        if not selected or path.stem in selected
    ]
    if not assemblies:
        raise SystemExit("no matching assemblies found")
    out_path = root / "busco"
    log_dir = root / "logs" / "busco"
    metrics = root / "metrics" / "busco.tsv"
    out_path.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)
    rows = read_rows(metrics)

    for assembly in assemblies:
        tool = assembly.stem
        previous = next((row for row in rows if row.get("tool") == tool and row.get("status") == "ok"), None)
        if previous:
            if args.prune_work and (out_path / safe_name(tool)).exists():
                evidence = preserve_evidence(
                    out_path / safe_name(tool), root / "metrics" / "busco_evidence" / tool
                )
                if evidence.get("short_summary"):
                    previous["summary"] = str(evidence["short_summary"])
                    write_rows(metrics, rows)
                shutil.rmtree(out_path / safe_name(tool))
                print(f"[{tool}] pruned regenerable BUSCO work", flush=True)
            print(f"[{tool}] BUSCO already complete; skipping", flush=True)
            continue
        run_name = safe_name(tool)
        command = [
            args.busco,
            "-i",
            str(assembly),
            "-o",
            run_name,
            "--out_path",
            str(out_path),
            "-m",
            "transcriptome",
            "-l",
            str(lineage),
            "-c",
            str(max(1, args.threads)),
            "--offline",
            "--force",
            "--opt-out-run-stats",
        ]
        log = log_dir / f"{tool}.log"
        started = time.perf_counter()
        print(f"[{tool}] BUSCO starting", flush=True)
        with log.open("w") as handle:
            handle.write("$ " + shlex.join(command) + "\n")
            handle.flush()
            proc = subprocess.run(
                command,
                stdout=handle,
                stderr=subprocess.STDOUT,
                text=True,
                env=tool_env(),
            )
        seconds = time.perf_counter() - started
        summary = find_summary(out_path / run_name)
        parsed = parse_summary(summary) if summary else {}
        row = {
            "tool": tool,
            "status": "ok" if proc.returncode == 0 and parsed else "failed",
            "returncode": str(proc.returncode),
            "seconds": f"{seconds:.3f}",
            "lineage": lineage.name,
            "busco_version": probe_version(args.busco),
            "complete_percent": parsed.get("C", ""),
            "single_percent": parsed.get("S", ""),
            "duplicated_percent": parsed.get("D", ""),
            "fragmented_percent": parsed.get("F", ""),
            "missing_percent": parsed.get("M", ""),
            "busco_n": parsed.get("n", ""),
            "summary": str(summary or ""),
            "log": str(log),
            "command": shlex.join(command),
        }
        rows = [old for old in rows if old.get("tool") != tool] + [row]
        write_rows(metrics, rows)
        print(
            f"[{tool}] {row['status']} C={row['complete_percent']} "
            f"S={row['single_percent']} D={row['duplicated_percent']}",
            flush=True,
        )
        if row["status"] != "ok":
            return 1
        if args.prune_work:
            evidence = preserve_evidence(out_path / run_name, root / "metrics" / "busco_evidence" / tool)
            row["summary"] = str(evidence.get("short_summary", summary or ""))
            rows = [old for old in rows if old.get("tool") != tool] + [row]
            write_rows(metrics, rows)
            shutil.rmtree(out_path / run_name)
            print(f"[{tool}] pruned regenerable BUSCO work", flush=True)
    return 0


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", value)


def find_summary(directory: Path) -> Path | None:
    candidates = sorted(directory.rglob("short_summary*.txt"))
    return candidates[-1] if candidates else None


def preserve_evidence(directory: Path, destination: Path) -> dict[str, Path]:
    """Copy the compact BUSCO evidence needed to audit reported percentages."""
    destination.mkdir(parents=True, exist_ok=True)
    patterns = {
        "short_summary": "short_summary*.txt",
        "full_table": "full_table.tsv",
        "missing_busco_list": "missing_busco_list.tsv",
    }
    copied: dict[str, Path] = {}
    for label, pattern in patterns.items():
        candidates = sorted(directory.rglob(pattern))
        if not candidates:
            continue
        source = candidates[-1]
        target = destination / source.name
        shutil.copy2(source, target)
        copied[label] = target.resolve()
    return copied


def parse_summary(path: Path) -> dict[str, str]:
    text = path.read_text(errors="replace")
    match = re.search(
        r"C:([0-9.]+)%\[S:([0-9.]+)%,D:([0-9.]+)%\],F:([0-9.]+)%,M:([0-9.]+)%,n:(\d+)",
        text,
    )
    if not match:
        return {}
    return dict(zip(("C", "S", "D", "F", "M", "n"), match.groups()))


def probe_version(executable: str) -> str:
    proc = subprocess.run(
        [executable, "--version"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=tool_env(),
    )
    return " ".join(proc.stdout.split())


def tool_env() -> dict[str, str]:
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join(
        ["/opt/benchmark/user/miniforge3/bin", "/opt/benchmark/user/miniforge3/envs/mintx-bench/bin", env.get("PATH", "")]
    )
    env["PYTHONNOUSERSITE"] = "1"
    return env


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
