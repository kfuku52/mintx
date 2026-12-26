#!/usr/bin/env python3
"""Quantify and evaluate assembled transcripts on the pinned spike-in panel.

Assemblies are produced by ``run_real_rnaseq_assemblers.py`` under the same
benchmark root.  This runner competitively maps the original biological reads
back to every assembly with Salmon, aligns each assembly to SIRV/ERCC truth,
and writes one comparable, input-hash-bound metrics table.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shlex
import shutil
import subprocess
from pathlib import Path

try:
    from . import evaluate_spike_in
    from .atomic_output import staged_output
except ImportError:
    import evaluate_spike_in  # type: ignore[no-redef]
    from atomic_output import staged_output  # type: ignore[no-redef]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--left", type=Path)
    parser.add_argument("--right", type=Path)
    parser.add_argument("--truth", type=Path)
    parser.add_argument("--concentrations", type=Path)
    parser.add_argument(
        "--tools",
        default="",
        help="comma-separated assembler labels; default is every successful resource row",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--salmon", default="salmon")
    parser.add_argument("--minimap2", default="minimap2")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    if args.threads <= 0:
        parser.error("--threads must be positive")
    root = args.root.resolve()
    left = (args.left or root / "data" / "ERR1898120_1.fastq.gz").resolve()
    right = (args.right or root / "data" / "ERR1898120_2.fastq.gz").resolve()
    truth = (args.truth or root / "reference" / "SIRV_ERCC.truth.fa").resolve()
    concentrations = (
        args.concentrations or root / "reference" / "SIRV_ERCC.truth.tsv"
    ).resolve()
    input_manifest = root / "metadata" / "input_manifest.json"
    resources_path = root / "metrics" / "assembler_resources.tsv"
    for path in (left, right, truth, concentrations, input_manifest, resources_path):
        if not path.exists():
            raise SystemExit(f"missing required benchmark input: {path}")
    verify_prepared_inputs(input_manifest, left, right, truth, concentrations)

    resources = read_rows(resources_path)
    indexed_resources = {row["tool"]: row for row in resources}
    if args.tools:
        tools = [value.strip() for value in args.tools.split(",") if value.strip()]
    else:
        tools = [
            row["tool"]
            for row in resources
            if row.get("status") == "ok" and row.get("assembly")
        ]
    if not tools:
        raise SystemExit("no completed assemblers to evaluate")

    salmon = require_executable(args.salmon)
    minimap2 = require_executable(args.minimap2)
    metrics_root = root / "metrics" / "spike-in"
    log_root = root / "logs" / "spike-in"
    metrics_root.mkdir(parents=True, exist_ok=True)
    log_root.mkdir(parents=True, exist_ok=True)
    output = root / "metrics" / "spike_in.tsv"
    dataset = "E-MTAB-5522_ERR1898120"
    input_hashes = {
        "left_sha256": sha256(left),
        "right_sha256": sha256(right),
        "truth_sha256": sha256(truth),
        "concentrations_sha256": sha256(concentrations),
    }
    read_mapping = reference_read_mapping_metrics(
        metrics_root / "input_to_spikes.json",
        minimap2,
        truth,
        left,
        right,
        input_hashes,
        args.threads,
        force=args.force,
    )

    for tool in tools:
        if tool not in indexed_resources:
            raise SystemExit(f"missing assembler resource row for {tool!r}")
        resource = indexed_resources[tool]
        if resource.get("status") != "ok":
            raise SystemExit(f"assembler {tool!r} is not complete")
        assembly = Path(resource["assembly"]).resolve()
        if not assembly.exists():
            raise SystemExit(f"missing assembly for {tool!r}: {assembly}")
        signature = {
            "schema": 1,
            "tool": tool,
            "assembly_sha256": sha256(assembly),
            **input_hashes,
            "salmon": probe_version([salmon, "--version"]),
            "minimap2": probe_version([minimap2, "--version"]),
        }
        tool_root = metrics_root / safe_label(tool)
        quant = tool_root / "salmon" / "quant.sf"
        paf = tool_root / "assembly_to_spikes.paf"
        run_manifest = tool_root / "run.json"
        cached = (
            not args.force
            and quant.exists()
            and paf.exists()
            and run_manifest.exists()
            and json.loads(run_manifest.read_text()).get("signature") == signature
        )
        commands: list[list[str]] = []
        if not cached:
            if tool_root.exists():
                shutil.rmtree(tool_root)
            tool_root.mkdir(parents=True)
            index = tool_root / "salmon-index"
            salmon_dir = tool_root / "salmon"
            index_command = [
                salmon,
                "index",
                "-t",
                str(assembly),
                "-i",
                str(index),
                "-p",
                str(args.threads),
            ]
            quant_command = [
                salmon,
                "quant",
                "-i",
                str(index),
                "-l",
                "A",
                "-1",
                str(left),
                "-2",
                str(right),
                "-p",
                str(args.threads),
                "--validateMappings",
                "--seqBias",
                "--gcBias",
                "-o",
                str(salmon_dir),
            ]
            minimap_command = [
                minimap2,
                "-x",
                "asm5",
                "-c",
                "--secondary=yes",
                "-N",
                "20",
                str(truth),
                str(assembly),
            ]
            commands = [index_command, quant_command, minimap_command]
            run_logged(index_command, log_root / f"{safe_label(tool)}.salmon-index.log")
            run_logged(quant_command, log_root / f"{safe_label(tool)}.salmon-quant.log")
            with paf.open("w") as output_handle:
                run_logged(
                    minimap_command,
                    log_root / f"{safe_label(tool)}.minimap2.log",
                    stdout=output_handle,
                )
            atomic_write_json(
                run_manifest,
                {
                    "signature": signature,
                    "commands": [shlex.join(command) for command in commands],
                },
            )

        evaluate_spike_in.main(
            [
                "--tool",
                tool,
                "--dataset",
                dataset,
                "--truth",
                str(truth),
                "--assembly",
                str(assembly),
                "--concentrations",
                str(concentrations),
                "--quant",
                str(quant),
                "--paf",
                str(paf),
                "--out",
                str(output),
            ]
        )
        enrich_metrics(
            output,
            tool,
            dataset,
            resource,
            input_manifest,
            read_mapping,
        )
        print(f"[{tool}] {'cached' if cached else 'evaluated'}", flush=True)
    return 0


def verify_prepared_inputs(
    manifest_path: Path,
    left: Path,
    right: Path,
    truth: Path,
    concentrations: Path,
) -> None:
    manifest = json.loads(manifest_path.read_text())
    prepared = manifest.get("prepared", {})
    expected = {
        left: prepared.get("reads", {}).get("left_sha256"),
        right: prepared.get("reads", {}).get("right_sha256"),
        truth: prepared.get("combined_truth", {}).get("sha256"),
        concentrations: prepared.get("concentrations", {}).get("sha256"),
    }
    missing = [str(path) for path, checksum in expected.items() if not checksum]
    if missing:
        raise SystemExit(f"input manifest lacks hashes for: {', '.join(missing)}")
    mismatches = [
        str(path) for path, checksum in expected.items() if sha256(path) != checksum
    ]
    if mismatches:
        raise SystemExit(f"prepared-input hash mismatch: {', '.join(mismatches)}")


def enrich_metrics(
    path: Path,
    tool: str,
    dataset: str,
    resource: dict[str, str],
    input_manifest: Path,
    read_mapping: dict[str, object] | None = None,
) -> None:
    rows = read_rows(path)
    for row in rows:
        if row.get("tool") == tool and row.get("dataset") == dataset:
            peak = number(resource.get("peak_rss_bytes", ""))
            row.update(
                {
                    "actual_rnaseq": "1",
                    "study_accession": "E-MTAB-5522",
                    "run_accession": "ERR1898120",
                    "assembly_seconds": resource.get("seconds", ""),
                    "peak_rss_bytes": resource.get("peak_rss_bytes", ""),
                    "peak_ram_gib": f"{peak / (1024**3):.8f}" if peak else "",
                    "peak_work_bytes": resource.get("peak_work_bytes", ""),
                    "input_manifest_sha256": sha256(input_manifest),
                }
            )
            if read_mapping:
                row.update({key: str(value) for key, value in read_mapping.items()})
    write_rows(path, rows)


def reference_read_mapping_metrics(
    cache: Path,
    minimap2: str,
    truth: Path,
    left: Path,
    right: Path,
    input_hashes: dict[str, str],
    threads: int,
    *,
    force: bool,
) -> dict[str, object]:
    signature = {"schema": 1, "minimap2": probe_version([minimap2, "--version"]), **input_hashes}
    if not force and cache.exists():
        cached = json.loads(cache.read_text())
        if cached.get("signature") == signature:
            return dict(cached["metrics"])
    command = [
        minimap2,
        "-t",
        str(threads),
        "-ax",
        "sr",
        str(truth),
        str(left),
        str(right),
    ]
    process = subprocess.Popen(
        command,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    assert process.stdout is not None
    primary = 0
    mapped = 0
    proper = 0
    for line in process.stdout:
        if line.startswith("@"):
            continue
        fields = line.split("\t", 3)
        if len(fields) < 2:
            continue
        flag_value = int(fields[1])
        if flag_value & (0x100 | 0x800):
            continue
        primary += 1
        if not flag_value & 0x4:
            mapped += 1
        if flag_value & 0x2:
            proper += 1
    stderr = process.stderr.read() if process.stderr is not None else ""
    returncode = process.wait()
    if returncode != 0:
        raise subprocess.CalledProcessError(returncode, command, stderr=stderr)
    metrics: dict[str, object] = {
        "input_read_ends": primary,
        "spike_primary_mapped_read_ends": mapped,
        "spike_primary_mapping_rate": f"{mapped / primary:.8f}" if primary else "0",
        "spike_proper_pair_read_ends": proper,
        "spike_proper_pair_rate": f"{proper / primary:.8f}" if primary else "0",
    }
    atomic_write_json(cache, {"signature": signature, "metrics": metrics, "command": shlex.join(command)})
    return metrics


def number(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def run_logged(command: list[str], log: Path, stdout: object | None = None) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as error_handle:
        subprocess.run(
            command,
            check=True,
            stdout=stdout if stdout is not None else error_handle,
            stderr=error_handle,
        )


def require_executable(command: str) -> str:
    resolved = shutil.which(command)
    if resolved is None:
        raise SystemExit(f"required executable not found: {command}")
    return resolved


def probe_version(command: list[str]) -> str:
    completed = subprocess.run(
        command,
        check=False,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    return completed.stdout.strip().splitlines()[0] if completed.stdout.strip() else ""


def safe_label(value: str) -> str:
    return "".join(character if character.isalnum() or character in "-_." else "_" for character in value)


def sha256(path: Path) -> str:
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with staged_output(path) as temporary, temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def atomic_write_json(path: Path, value: object) -> None:
    with staged_output(path) as temporary:
        temporary.write_text(json.dumps(value, indent=2) + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
