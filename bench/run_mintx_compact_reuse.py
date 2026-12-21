#!/usr/bin/env python3
"""Measure MinTx compact output while reusing standard k-specific builds.

Standard and compact profiles differ only in the final multi-k read-rescue
selection.  Reusing identical k-specific FASTAs avoids repeating the expensive
assembly stage.  Reported E2E time is the sum of the measured k-stage times and
the independently measured compact merge time; peak RSS/work are maxima over
those stages.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shlex
import shutil
import subprocess
import time
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument(
        "--mintx-bin", required=True, type=Path,
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--standard-work", required=True, type=Path)
    args = parser.parse_args()

    root = args.root.resolve()
    repo = Path(__file__).resolve().parents[1]
    standard_work = args.standard_work.resolve()
    run_rows = read_rows(standard_work / "mintx_multik.runs.tsv")
    by_k = {int(row["k"]): row for row in run_rows if row.get("status") == "assembled"}
    expected = (19, 21, 25, 31)
    missing = [k for k in expected if k not in by_k or not Path(by_k[k]["fasta"]).is_file()]
    if missing:
        raise SystemExit(f"missing completed standard k outputs: {missing}")

    outdir = root / "tmp" / "assembler-work" / "mintx-compact-reuse"
    if outdir.exists():
        remove_tree(outdir)
    outdir.mkdir(parents=True)
    log = root / "logs" / "assemblers" / "mintx-compact.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    command = [
        "/usr/bin/time",
        "-l",
        "python3",
        str(repo / "bench" / "run_mintx_multik.py"),
        "--left",
        str(args.left.resolve()),
        "--right",
        str(args.right.resolve()),
        "--outdir",
        str(outdir),
        "--mintx-bin",
        str(args.mintx_bin.resolve()),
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
        "compact",
    ]
    for k in expected:
        command.extend(["--input-fasta", f"{k}={Path(by_k[k]['fasta']).resolve()}"])
    started = time.perf_counter()
    with log.open("w") as handle:
        handle.write("$ " + shlex.join(command) + "\n")
        handle.flush()
        proc = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, text=True)
    merge_seconds = time.perf_counter() - started
    text = log.read_text(errors="replace")
    match = re.findall(r"^\s*(\d+)\s+maximum resident set size\s*$", text, re.MULTILINE)
    merge_rss = int(match[-1]) if match else 0
    assembly = outdir / "mintx_multik.fa"
    if proc.returncode != 0 or not assembly.is_file():
        raise SystemExit(f"compact reuse failed; see {log}")

    retained = root / "assemblies" / "mintx-compact.fa"
    retained.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(assembly, retained)
    artifacts = root / "metrics" / "tool-artifacts" / "mintx-compact"
    artifacts.mkdir(parents=True, exist_ok=True)
    for source in outdir.glob("*.tsv"):
        shutil.copy2(source, artifacts / source.name)

    resources = root / "metrics" / "assembler_resources.tsv"
    resource_rows = read_rows(resources)
    standard = next(
        row for row in resource_rows if row.get("tool") == "mintx-standard" and row.get("status") == "ok"
    )
    k_seconds = sum(float(by_k[k]["seconds"]) for k in expected)
    e2e_seconds = k_seconds + merge_seconds
    peak_rss = max(int(standard.get("peak_rss_bytes") or 0), merge_rss)
    peak_work = max(int(standard.get("peak_work_bytes") or 0), directory_bytes(outdir))
    version = probe_version(args.mintx_bin.resolve())
    row = {
        "tool": "mintx-compact",
        "status": "ok",
        "returncode": "0",
        "seconds": f"{e2e_seconds:.3f}",
        "peak_rss_bytes": str(peak_rss),
        "peak_work_bytes": str(peak_work),
        "assembly": str(retained),
        "version": version,
        "started_epoch": "",
        "finished_epoch": "",
        "command": shlex.join(command),
        "log": str(log),
    }
    resource_rows = [old for old in resource_rows if old.get("tool") != "mintx-compact"] + [row]
    write_rows(resources, resource_rows)
    metadata = {
        "execution_model": "shared identical k-specific assemblies; measured compact post-processing",
        "k_stage_seconds": k_seconds,
        "compact_postprocess_seconds": merge_seconds,
        "e2e_seconds": e2e_seconds,
        "standard_profile_peak_rss_bytes": int(standard.get("peak_rss_bytes") or 0),
        "compact_postprocess_peak_rss_bytes": merge_rss,
        "reported_peak_rss_bytes": peak_rss,
        "input_fastas": {str(k): str(Path(by_k[k]["fasta"]).resolve()) for k in expected},
        "command": command,
    }
    (root / "metadata" / "mintx_compact_reuse.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False) + "\n"
    )
    print(f"compact E2E {e2e_seconds:.3f}s; postprocess {merge_seconds:.3f}s; RSS {peak_rss}")
    return 0


def probe_version(executable: Path) -> str:
    proc = subprocess.run(
        [str(executable), "--version"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    return " ".join(proc.stdout.split())[:500]


def directory_bytes(path: Path) -> int:
    return sum(item.stat().st_size for item in path.rglob("*") if item.is_file())


def remove_tree(path: Path) -> None:
    for child in sorted(path.rglob("*"), key=lambda item: len(item.parts), reverse=True):
        if child.is_file() or child.is_symlink():
            child.unlink()
        elif child.is_dir():
            child.rmdir()
    path.rmdir()


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
