#!/usr/bin/env python3
"""Run real-RNA-seq assemblers sequentially with bounded disk use.

Each tool gets an isolated working directory.  The final FASTA and small
diagnostic files are retained, while bulky intermediates are removed after a
successful run.  Wall time, maximum RSS (macOS time or Linux wait4), and peak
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
import sys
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
        "--tool-bin-dir",
        type=Path,
        default=Path("/opt/benchmark/user/miniforge3/envs/mintx-bench/bin"),
        help="directory containing the external assemblers and their interpreters",
    )
    parser.add_argument(
        "--mintx-standard-label",
        default="mintx-standard",
        help="resource/assembly label for the standard legacy profile",
    )
    parser.add_argument(
        "--mintx-v2-label",
        default="mintx-v2",
        help="resource/assembly label for the v2 profile (for example mintx-v2-native)",
    )
    parser.add_argument(
        "--tools",
        default="mintx-v2,rnaspades,rnabloom",
        help="comma-separated tools, including the optional mintx-v3 profile",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--v3-organism", choices=("eukaryote", "prokaryote"))
    depth = parser.add_mutually_exclusive_group()
    depth.add_argument("--high-depth", nargs="?", const="on", choices=("auto", "on", "off"))
    depth.add_argument("--v3-deep-support", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--fragment-storage", choices=("auto", "memory", "disk"))
    parser.add_argument("--scratch-dir", type=Path)
    parser.add_argument("--rnabloom-rcr", action="store_true",
                        help="use the RNA-Bloom 2.0.1 -rcr command used on SHIROKANE")
    parser.add_argument("--memory-gb", type=int, default=32)
    parser.add_argument(
        "--v2-threads",
        type=int,
        default=8,
        help="v2 bucket/graph workers; use 1 for the lowest-RAM profile",
    )
    parser.add_argument("--v2-k", type=int, default=27)
    parser.add_argument("--v2-min-len", type=int, default=100)
    parser.add_argument(
        "--v2-min-count",
        type=int,
        default=3,
        help="first-pass exact solid k-mer threshold for the mintx-v2 profile",
    )
    parser.add_argument(
        "--v2-corrected-min-count",
        type=int,
        default=2,
        help="second-pass threshold for two-anchor mercy windows",
    )
    parser.add_argument(
        "--v2-correction-rescue-mean-quality",
        type=int,
        default=30,
        help="second-pass low-count mean-evidence threshold",
    )
    parser.add_argument("--v2-correction-anchor-quality", type=int, default=30)
    parser.add_argument("--v2-correction-rescue-min-anchor-count", type=int, default=0)
    parser.add_argument("--v2-max-pair-bridge-hops", type=int, default=16)
    parser.add_argument(
        "--v2-max-weak-tip-kmers",
        type=int,
        default=16,
        help="prune attached low-count graph tips up to this many k-mers; 0 disables",
    )
    parser.add_argument(
        "--v2-observed-edges",
        action="store_true",
        help="retain only graph edges observed as consecutive read k-mers",
    )
    parser.add_argument(
        "--v2-path-profile",
        choices=("single", "balanced", "conservative"),
        default="balanced",
        help=(
            "single keeps one conservative walk; balanced and conservative "
            "enable component flow with four variants per evidence seed"
        ),
    )
    parser.add_argument("--v2-component-flow-min-coverage", type=float, default=1.0)
    parser.add_argument("--v2-component-flow-max-paths", type=int, default=16_384)
    parser.add_argument("--v2-joint-path-cover", action="store_true")
    parser.add_argument("--v2-joint-path-cover-min-unique-support", type=int, default=2)
    parser.add_argument("--v2-fragment-competitive-prune", action="store_true")
    parser.add_argument("--v2-fragment-prune-min-abundance", type=float, default=1e-10)
    parser.add_argument(
        "--v2-whole-path-witness",
        action="store_true",
        help="use complete long read/fragment witnesses for v2 branch alternatives",
    )
    parser.add_argument(
        "--v2-accumulated-low-k",
        type=int,
        default=0,
        help="low k used only for two-anchor proposals before the primary v2 graph",
    )
    parser.add_argument("--v2-accumulated-min-unitig-coverage", type=float, default=3.0)
    parser.add_argument("--v2-accumulated-max-novel-run", type=int, default=16)
    parser.add_argument("--v2-multi-k-rescue", action="store_true")
    parser.add_argument("--v2-multi-k-rescue-min-read-support", type=int, default=8)
    parser.add_argument("--v2-multi-k-rescue-min-pair-support", type=int, default=4)
    parser.add_argument("--v2-paired-terminal-extension-rounds", type=int, default=0)
    parser.add_argument(
        "--v2-paired-terminal-extension-min-mate-kmers", type=int, default=2
    )
    parser.add_argument("--v2-discovery-min-read-support", type=int, default=8)
    parser.add_argument("--v2-discovery-min-pair-support", type=int, default=2)
    parser.add_argument(
        "--v2-local-refinement-mode",
        choices=("off", "audit", "apply", "graph-audit", "graph-apply"),
        default="off",
        help=(
            "off disables the read store; audit builds the store and active-region "
            "sidecar; apply also enables certified terminal patches; graph-audit "
            "and graph-apply select bounded two-sided primary graph repair"
        ),
    )
    parser.add_argument(
        "--v2-spectral-correction",
        dest="v2_spectral_correction",
        action="store_true",
        help="enable isolated substitution correction and two-anchor window mercy",
    )
    parser.add_argument(
        "--no-v2-spectral-correction",
        dest="v2_spectral_correction",
        action="store_false",
    )
    parser.set_defaults(v2_spectral_correction=True)
    parser.add_argument("--timeout-minutes", type=float, default=0.0)
    parser.add_argument("--min-free-gb", type=float, default=8.0)
    parser.add_argument("--translig-bin", type=Path)
    parser.add_argument("--keep-work", action="store_true")
    parser.add_argument("--keep-failed-work", action="store_true")
    args = parser.parse_args()

    if (
        args.v2_k <= 0
        or args.v2_min_len < args.v2_k
        or args.v2_min_count <= 0
        or args.v2_corrected_min_count <= 0
    ):
        parser.error("v2 k-mer thresholds must be positive")
    if args.scratch_dir is not None and args.fragment_storage == "memory":
        parser.error("--scratch-dir is incompatible with --fragment-storage memory")
    if args.v2_threads <= 0:
        parser.error("--v2-threads must be positive")
    if not 1 <= args.v2_correction_rescue_mean_quality <= 60:
        parser.error("--v2-correction-rescue-mean-quality must be in 1..=60")
    if not 1 <= args.v2_correction_anchor_quality <= 60:
        parser.error("--v2-correction-anchor-quality must be in 1..=60")
    if args.v2_correction_rescue_min_anchor_count < 0:
        parser.error("--v2-correction-rescue-min-anchor-count must be non-negative")
    if args.v2_max_pair_bridge_hops < 0:
        parser.error("--v2-max-pair-bridge-hops must be non-negative")
    if args.v2_max_weak_tip_kmers < 0:
        parser.error("--v2-max-weak-tip-kmers must be non-negative")
    if args.v2_component_flow_min_coverage <= 0:
        parser.error("--v2-component-flow-min-coverage must be positive")
    if args.v2_component_flow_max_paths <= 0:
        parser.error("--v2-component-flow-max-paths must be positive")
    if args.v2_accumulated_low_k < 0 or (
        args.v2_accumulated_low_k > 0
        and (
            args.v2_accumulated_low_k < 3
            or args.v2_accumulated_low_k >= args.v2_k
            or args.v2_accumulated_min_unitig_coverage <= 0
            or args.v2_accumulated_max_novel_run <= 0
        )
    ):
        parser.error("v2 accumulated low-k settings are invalid")
    if args.v2_multi_k_rescue and (
        args.v2_accumulated_low_k == 0
        or (
            args.v2_multi_k_rescue_min_read_support <= 0
            and args.v2_multi_k_rescue_min_pair_support <= 0
        )
    ):
        parser.error("v2 multi-k rescue requires a low k and a positive support threshold")
    if args.v2_fragment_competitive_prune and not (
        0 < args.v2_fragment_prune_min_abundance <= 1
    ):
        parser.error("v2 fragment-prune abundance must be in (0, 1]")
    if args.v2_joint_path_cover and (
        args.v2_path_profile == "single"
        or args.v2_joint_path_cover_min_unique_support <= 0
    ):
        parser.error("v2 joint path cover requires a component-flow path profile")
    if args.v2_paired_terminal_extension_rounds < 0 or (
        args.v2_paired_terminal_extension_rounds > 0
        and args.v2_paired_terminal_extension_min_mate_kmers <= 0
    ):
        parser.error("v2 paired terminal-extension settings are invalid")
    if (
        args.v2_discovery_min_read_support < 0
        or args.v2_discovery_min_pair_support < 0
    ):
        parser.error("v2 discovery support thresholds must be non-negative")
    for option, label in (
        ("--mintx-standard-label", args.mintx_standard_label),
        ("--mintx-v2-label", args.mintx_v2_label),
    ):
        if not label or any(
            not (character.isalnum() or character in "-_.") for character in label
        ):
            parser.error(f"{option} must contain only letters, digits, '-', '_', or '.'")
    if len({args.mintx_standard_label, "mintx-compact", args.mintx_v2_label, "mintx-v3"}) != 4:
        parser.error("MinTx benchmark labels must be distinct")

    root = args.root.resolve()
    left = args.left.resolve()
    right = args.right.resolve()
    mintx_bin = args.mintx_bin.resolve()
    repo = Path(__file__).resolve().parents[1]
    env_bin = args.tool_bin_dir.resolve()
    base_bin = Path("/opt/benchmark/user/miniforge3/bin")
    translig_bin = args.translig_bin.resolve() if args.translig_bin else None

    for path in (left, right, mintx_bin):
        if not path.exists():
            raise SystemExit(f"missing required input: {path}")

    selected = [part.strip() for part in args.tools.split(",") if part.strip()]
    allowed = {
        args.mintx_standard_label,
        "mintx-compact",
        args.mintx_v2_label,
        "mintx-v3",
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
        v2_k=args.v2_k,
        v2_min_len=args.v2_min_len,
        v2_min_count=args.v2_min_count,
        v2_corrected_min_count=args.v2_corrected_min_count,
        v2_correction_rescue_mean_quality=args.v2_correction_rescue_mean_quality,
        v2_correction_anchor_quality=args.v2_correction_anchor_quality,
        v2_correction_rescue_min_anchor_count=args.v2_correction_rescue_min_anchor_count,
        v2_max_pair_bridge_hops=args.v2_max_pair_bridge_hops,
        v2_max_weak_tip_kmers=args.v2_max_weak_tip_kmers,
        v2_observed_edges=args.v2_observed_edges,
        v2_path_profile=args.v2_path_profile,
        v2_component_flow_min_coverage=args.v2_component_flow_min_coverage,
        v2_component_flow_max_paths=args.v2_component_flow_max_paths,
        v2_joint_path_cover=args.v2_joint_path_cover,
        v2_joint_path_cover_min_unique_support=args.v2_joint_path_cover_min_unique_support,
        v2_fragment_competitive_prune=args.v2_fragment_competitive_prune,
        v2_fragment_prune_min_abundance=args.v2_fragment_prune_min_abundance,
        v2_whole_path_witness=args.v2_whole_path_witness,
        v2_accumulated_low_k=args.v2_accumulated_low_k,
        v2_accumulated_min_unitig_coverage=args.v2_accumulated_min_unitig_coverage,
        v2_accumulated_max_novel_run=args.v2_accumulated_max_novel_run,
        v2_multi_k_rescue=args.v2_multi_k_rescue,
        v2_multi_k_rescue_min_read_support=args.v2_multi_k_rescue_min_read_support,
        v2_multi_k_rescue_min_pair_support=args.v2_multi_k_rescue_min_pair_support,
        v2_paired_terminal_extension_rounds=args.v2_paired_terminal_extension_rounds,
        v2_paired_terminal_extension_min_mate_kmers=args.v2_paired_terminal_extension_min_mate_kmers,
        v2_spectral_correction=args.v2_spectral_correction,
        v2_threads=args.v2_threads,
        v2_discovery_min_read_support=args.v2_discovery_min_read_support,
        v2_discovery_min_pair_support=args.v2_discovery_min_pair_support,
        v2_local_refinement_mode=args.v2_local_refinement_mode,
        translig_bin=translig_bin,
        v3_organism=args.v3_organism,
        v3_deep_support=args.v3_deep_support,
        high_depth=args.high_depth,
        fragment_storage=args.fragment_storage,
        scratch_dir=args.scratch_dir,
        rnabloom_rcr=args.rnabloom_rcr,
        standard_label=args.mintx_standard_label,
        v2_label=args.mintx_v2_label,
    )

    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([str(env_bin), str(base_bin), env.get("PATH", "")])
    env["PYTHONNOUSERSITE"] = "1"
    resource_path = root / "metrics" / "assembler_resources.tsv"
    rows = read_rows(resource_path)
    timeout_seconds = args.timeout_minutes * 60.0 if args.timeout_minutes > 0 else None

    for spec in specs:
        previous = [row for row in rows if row.get("tool") == spec.name
                    and row.get("status") == "ok" and Path(str(row.get("assembly", ""))).is_file()]
        if previous:
            if previous[-1].get("command") != shlex.join(spec.command):
                raise SystemExit(f"{spec.name}: command changed; use a fresh --root for each condition")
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
                "cpu_seconds": result.get("cpu_seconds", ""),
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
    v2_k: int,
    v2_min_len: int,
    v2_min_count: int,
    v2_corrected_min_count: int,
    v2_correction_rescue_mean_quality: int,
    v2_correction_anchor_quality: int,
    v2_correction_rescue_min_anchor_count: int,
    v2_max_pair_bridge_hops: int,
    v2_max_weak_tip_kmers: int,
    v2_observed_edges: bool,
    v2_path_profile: str,
    v2_component_flow_min_coverage: float,
    v2_component_flow_max_paths: int,
    v2_joint_path_cover: bool,
    v2_joint_path_cover_min_unique_support: int,
    v2_fragment_competitive_prune: bool,
    v2_fragment_prune_min_abundance: float,
    v2_whole_path_witness: bool,
    v2_accumulated_low_k: int,
    v2_accumulated_min_unitig_coverage: float,
    v2_accumulated_max_novel_run: int,
    v2_multi_k_rescue: bool,
    v2_multi_k_rescue_min_read_support: int,
    v2_multi_k_rescue_min_pair_support: int,
    v2_paired_terminal_extension_rounds: int,
    v2_paired_terminal_extension_min_mate_kmers: int,
    v2_spectral_correction: bool,
    v2_threads: int,
    v2_discovery_min_read_support: int,
    v2_discovery_min_pair_support: int,
    v2_local_refinement_mode: str,
    translig_bin: Path | None,
    standard_label: str = "mintx-standard",
    v2_label: str = "mintx-v2",
    v3_organism: str | None = None,
    v3_deep_support: bool = False,
    rnabloom_rcr: bool = False,
    high_depth: str | None = None,
    fragment_storage: str | None = None,
    scratch_dir: Path | None = None,
) -> list[ToolSpec]:
    specs: dict[str, ToolSpec] = {}
    for name, profile in ((standard_label, "standard"), ("mintx-compact", "compact")):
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

    out = work_root / v2_label
    v2_command = [
        str(mintx_bin),
        "assemble",
        "--engine",
        "v2",
        "--left",
        str(left),
        "--right",
        str(right),
        "--revcomp-right",
        "--v2-k",
        str(v2_k),
        "--v2-min-len",
        str(v2_min_len),
        "--v2-min-count",
        str(v2_min_count),
        "--v2-rescue-min-count",
        str(v2_min_count),
        "--v2-buckets",
        "64",
        "--v2-threads",
        str(v2_threads),
        "--v2-max-pair-bridge-hops",
        str(v2_max_pair_bridge_hops),
        "--v2-max-pair-bridge-bases",
        "1000",
        "--v2-max-pair-fragment-bases",
        "700",
        "--v2-max-weak-tip-kmers",
        str(v2_max_weak_tip_kmers),
        "--v2-dominant-edge-min-support",
        "2",
        "--v2-dominant-edge-ratio",
        "1.5",
        "--v2-max-extension-unitigs",
        "256",
        "--v2-max-path-variants",
        "1" if v2_path_profile == "single" else "4",
        "--v2-discovery-min-read-support",
        str(v2_discovery_min_read_support),
        "--v2-discovery-min-pair-support",
        str(v2_discovery_min_pair_support),
        "--work-dir",
        str(out / "tmp"),
        "--output",
        str(out / "mintx-v2.fa"),
        "--report",
        str(out / "mintx-v2.report.tsv"),
        "--component-confidence",
        str(out / "mintx-v2.confidence.tsv"),
        "--v2-tier-prefix",
        str(out / "mintx-v2"),
    ]
    v2_command.append(v2_spectral_correction_flag(v2_spectral_correction))
    if v2_spectral_correction:
        v2_command.extend(
            [
                "--v2-corrected-min-count",
                str(v2_corrected_min_count),
                "--v2-correction-min-gain",
                "2",
                "--v2-correction-min-solid-windows",
                "2",
                "--v2-correction-max-weak-run",
                "64",
                "--v2-correction-anchor-quality",
                str(v2_correction_anchor_quality),
                "--v2-correction-rescue-mean-quality",
                str(v2_correction_rescue_mean_quality),
                "--v2-correction-rescue-min-anchor-count",
                str(v2_correction_rescue_min_anchor_count),
            ]
        )
    if v2_observed_edges:
        v2_command.append("--v2-observed-edges")
    if v2_whole_path_witness:
        v2_command.append("--v2-whole-path-witness")
    if v2_fragment_competitive_prune:
        v2_command.extend(
            [
                "--v2-fragment-competitive-prune",
                "--v2-fragment-prune-min-abundance",
                str(v2_fragment_prune_min_abundance),
            ]
        )
    if v2_joint_path_cover:
        v2_command.extend(
            [
                "--v2-joint-path-cover",
                "--v2-joint-path-cover-min-unique-support",
                str(v2_joint_path_cover_min_unique_support),
            ]
        )
    if v2_accumulated_low_k > 0:
        v2_command.extend(
            [
                "--v2-accumulated-low-k",
                str(v2_accumulated_low_k),
                "--v2-accumulated-min-unitig-coverage",
                str(v2_accumulated_min_unitig_coverage),
                "--v2-accumulated-max-novel-run",
                str(v2_accumulated_max_novel_run),
            ]
        )
    if v2_multi_k_rescue:
        v2_command.extend(
            [
                "--v2-multi-k-rescue",
                "--v2-multi-k-rescue-min-read-support",
                str(v2_multi_k_rescue_min_read_support),
                "--v2-multi-k-rescue-min-pair-support",
                str(v2_multi_k_rescue_min_pair_support),
            ]
        )
    if v2_paired_terminal_extension_rounds > 0:
        v2_command.extend(
            [
                "--v2-paired-terminal-extension-rounds",
                str(v2_paired_terminal_extension_rounds),
                "--v2-paired-terminal-extension-min-mate-kmers",
                str(v2_paired_terminal_extension_min_mate_kmers),
            ]
        )
    v2_command.extend(
        v2_path_profile_flags(
            v2_path_profile,
            v2_component_flow_min_coverage,
            v2_component_flow_max_paths,
        )
    )
    v2_command.extend(v2_local_refinement_flags(v2_local_refinement_mode, out))
    specs[v2_label] = ToolSpec(
        name=v2_label,
        command=v2_command,
        assembly_candidates=(out / "mintx-v2.fa",),
        version_command=[str(mintx_bin), "--version"],
    )

    out = work_root / "mintx-v3"
    if v3_deep_support:
        high_depth = "on"
    specs["mintx-v3"] = ToolSpec(
        name="mintx-v3",
        command=[
            str(mintx_bin),
            "assemble",
            "--engine", "v3",
            "--v3-threads", str(threads),
            *(["--organism", v3_organism] if v3_organism else []),
            *(["--high-depth", high_depth] if high_depth else []),
            *(["--fragment-storage", fragment_storage] if fragment_storage else []),
            *(["--scratch-dir", str(scratch_dir.resolve())] if scratch_dir else []),
            "-1", str(left),
            "-2", str(right),
            "-o", str(out / "mintx-v3.fa"),
            "--report", str(out / "mintx-v3.report.tsv"),
            "--component-confidence", str(out / "mintx-v3.confidence.tsv"),
        ],
        assembly_candidates=(out / "mintx-v3.fa",),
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
            "-rcr" if rnabloom_rcr else "-revcomp-right",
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


def v2_path_profile_flags(
    profile: str, min_coverage: float, max_paths: int
) -> list[str]:
    if profile == "single":
        return []
    risk_limits = {"balanced": (6, 4), "conservative": (3, 2)}
    if profile not in risk_limits:
        raise ValueError(f"unknown v2 path profile: {profile}")
    non_dominant, unsupported = risk_limits[profile]
    flags = [
        "--v2-component-flow",
        "--v2-component-flow-min-coverage",
        str(min_coverage),
        "--v2-component-flow-max-paths",
        str(max_paths),
        "--v2-component-flow-max-non-dominant",
        str(non_dominant),
        "--v2-component-flow-max-unsupported",
        str(unsupported),
    ]
    if profile == "balanced":
        flags.insert(0, "--v2-balanced")
    return flags


def v2_spectral_correction_flag(enabled: bool) -> str:
    return "--v2-spectral-correction" if enabled else "--v2-no-spectral-correction"


def v2_local_refinement_flags(mode: str, output: Path) -> list[str]:
    if mode == "off":
        return []
    if mode not in {"audit", "apply", "graph-audit", "graph-apply"}:
        raise ValueError(f"unknown v2 local-refinement mode: {mode}")
    flags = [
        "--v2-read-store",
        str(output / "read-store"),
    ]
    if mode.startswith("graph-"):
        flags.extend([
            "--v2-local-repair", str(output / "local-repair.tsv"),
            "--v2-weak-tip-regions", str(output / "weak-tip-regions.tsv"),
        ])
        if mode == "graph-apply":
            flags.append("--v2-apply-local-repair")
        return flags
    flags.extend(["--v2-active-regions", str(output / "active-regions.tsv")])
    if mode == "apply":
        flags.append("--v2-apply-active-regions")
    return flags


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


def wait_linux(proc: subprocess.Popen, timeout: float | None):
    """Reap only the tool, excluding the concurrent disk monitor's children."""
    deadline = None if timeout is None else time.monotonic() + timeout
    while True:
        pid, status, usage = os.wait4(proc.pid, 0 if deadline is None else os.WNOHANG)
        if pid:
            proc.returncode = os.waitstatus_to_exitcode(status)
            return proc.returncode, usage
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise subprocess.TimeoutExpired(proc.args, timeout)
        time.sleep(min(0.01, remaining))


def run_timed(
    *,
    command: list[str],
    cwd: Path,
    log_path: Path,
    monitored_dir: Path,
    env: dict[str, str],
    timeout_seconds: float | None,
) -> dict[str, object]:
    linux = sys.platform.startswith("linux")
    timed_command = command if linux else ["/usr/bin/time", "-l", *command]
    usage = None
    stop = threading.Event()
    peak_work_bytes = 0

    def monitor() -> None:
        nonlocal peak_work_bytes
        while not stop.wait(1.0):
            peak_work_bytes = max(peak_work_bytes, directory_bytes(monitored_dir))

    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    try:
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
                if linux:
                    returncode, usage = wait_linux(proc, timeout_seconds)
                else:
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
    finally:
        stop.set()
        thread.join(timeout=2)
    peak_work_bytes = max(peak_work_bytes, directory_bytes(monitored_dir))
    rss = cpu = None
    if usage is not None:
        # Linux ru_maxrss is the largest individual process, in KiB.
        rss = usage.ru_maxrss * 1024
        cpu = usage.ru_utime + usage.ru_stime
    elif not linux:
        text = log_path.read_text(errors="replace")
        match = re.findall(r"^\s*(\d+)\s+maximum resident set size\s*$", text, re.MULTILINE)
        rss = match[-1] if match else None
    return {
        "returncode": returncode,
        "seconds": seconds,
        "timed_out": timed_out,
        "peak_rss_bytes": rss,
        "cpu_seconds": cpu,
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
    fields = list(dict.fromkeys(k for row in rows for k in row))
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
