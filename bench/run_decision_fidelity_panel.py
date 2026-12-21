#!/usr/bin/env python3
"""Run assembly, quantification, and decision-fidelity evaluation for a panel."""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path


DEFAULT_TOOLS = (
    "oracle,mintx,mintx_unitigs,mintx_precise,"
    "rnaspades,trinity,rnabloom,translig"
)
ASSEMBLER_TOOLS = {
    "mintx",
    "mintx_multik",
    "mintx_unitigs",
    "mintx_precise",
    "rnaspades",
    "trinity",
    "rnabloom",
    "translig",
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--tools", default=DEFAULT_TOOLS)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument(
        "--mintx-bin", default="target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument(
        "--mintx-min-count",
        type=int,
        default=4,
        help=(
            "MinTx solid k-mer threshold; defaults to the product CLI value so "
            "continuous-full high-error adaptation remains available"
        ),
    )
    parser.add_argument(
        "--conda-prefix",
        type=Path,
        default=Path("/opt/benchmark/user/miniforge3/envs/mintx-bench"),
    )
    parser.add_argument("--salmon-bin", type=Path)
    parser.add_argument("--rscript", type=Path)
    parser.add_argument(
        "--translig-bin",
        type=Path,
        default=Path(__file__).with_name("run_translig_container.sh"),
    )
    parser.add_argument(
        "--compare-script", type=Path, default=Path(__file__).with_name("compare.py")
    )
    parser.add_argument(
        "--assignment-script",
        type=Path,
        default=Path(__file__).with_name("evaluate_gene_isoform_calls.py"),
    )
    parser.add_argument(
        "--evaluation-script",
        type=Path,
        default=Path(__file__).with_name("evaluate_decision_fidelity.py"),
    )
    parser.add_argument("--case", action="append", default=[])
    parser.add_argument("--max-cases", type=int, default=0)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--cleanup-intermediates", action="store_true")
    args = parser.parse_args(argv)

    if args.threads < 1:
        parser.error("--threads must be positive")
    tools = parse_tools(args.tools)
    env = benchmark_env(args.conda_prefix)
    salmon_bin = args.salmon_bin or args.conda_prefix / "bin" / "salmon"
    rscript = args.rscript or args.conda_prefix / "bin" / "Rscript"
    require_paths(
        [
            Path(args.mintx_bin),
            salmon_bin,
            rscript,
            args.compare_script,
            args.assignment_script,
            args.evaluation_script,
        ]
    )
    args.outdir.mkdir(parents=True, exist_ok=True)

    manifest = read_tsv(args.manifest)
    if args.case:
        selected = set(args.case)
        manifest = [row for row in manifest if row["case_id"] in selected]
    if args.max_cases:
        manifest = manifest[: args.max_cases]
    if not manifest:
        raise SystemExit("no manifest cases selected")

    panel_rows: list[dict[str, object]] = []
    panel_summary = args.outdir / "decision_fidelity_runs.tsv"
    for case_index, case in enumerate(manifest, start=1):
        print(f"[{case_index}/{len(manifest)}] {case['case_id']}", flush=True)
        case_rows = run_case(args, case, tools, env, salmon_bin, rscript)
        panel_rows.extend(case_rows)
        write_rows(panel_summary, panel_rows)
    print(panel_summary)
    return 0


def run_case(
    args: argparse.Namespace,
    case: dict[str, str],
    tools: list[str],
    env: dict[str, str],
    salmon_bin: Path,
    rscript: Path,
) -> list[dict[str, object]]:
    case_id = case["case_id"]
    case_out = args.outdir / case_id
    case_out.mkdir(parents=True, exist_ok=True)
    assembly_run = case_out / "assembly_run"
    assembly_tools = [tool for tool in tools if tool in ASSEMBLER_TOOLS]
    assembly_summary_path = assembly_run / "summary.tsv"
    if assembly_tools and (args.force or not assembly_summary_path.exists()):
        if args.force and assembly_run.exists():
            shutil.rmtree(assembly_run)
        cmd = [
            sys.executable,
            str(args.compare_script),
            "--tools",
            ",".join(assembly_tools),
            "--outdir",
            str(assembly_run),
            "--left",
            case["pool_left"],
            "--right",
            case["pool_right"],
            "--truth",
            case["truth"],
            "--mintx-bin",
            str(Path(args.mintx_bin).resolve()),
            "--mintx-revcomp-right",
            "--mintx-primary-output-mode",
            "continuous-full",
            "--translig-bin",
            str(args.translig_bin.resolve()),
            "--k",
            "25",
            "--min-count",
            str(args.mintx_min_count),
            "--min-len",
            "120",
            "--threads",
            str(args.threads),
        ]
        run_plain(cmd, case_out / "compare.log", env)

    assembly_rows = (
        {row["tool"]: row for row in read_tsv(assembly_summary_path)}
        if assembly_summary_path.exists()
        else {}
    )
    design = read_tsv(Path(case["design"]))
    rows: list[dict[str, object]] = []
    for tool in tools:
        tool_out = case_out / tool
        metric_path = tool_out / "decision_metrics.tsv"
        if metric_path.exists() and not args.force:
            row = metric_tsv_to_dict(metric_path)
            rows.append(row)
            continue
        if args.force and tool_out.exists():
            shutil.rmtree(tool_out)
        tool_out.mkdir(parents=True, exist_ok=True)

        assembly_row = (
            oracle_assembly_row(case) if tool == "oracle" else assembly_rows.get(tool)
        )
        base_row: dict[str, object] = {
            "case_id": case_id,
            "seed": case["seed"],
            "scenario": case["scenario"],
            "tool": tool,
        }
        if not assembly_row:
            base_row.update({"status": "failed", "failure_stage": "assembly_missing"})
            write_metric_tsv(metric_path, base_row)
            rows.append(base_row)
            continue
        if assembly_row.get("status") not in {"ok", "oracle"}:
            base_row.update(
                {
                    "status": "failed",
                    "failure_stage": "assembly",
                    "assembly_status": assembly_row.get("status", ""),
                    "assembly_returncode": assembly_row.get("returncode", ""),
                }
            )
            write_metric_tsv(metric_path, base_row)
            rows.append(base_row)
            continue

        try:
            row = run_tool_downstream(
                args,
                case,
                design,
                tool,
                tool_out,
                assembly_row,
                env,
                salmon_bin,
                rscript,
            )
        except Exception as error:
            base_row.update(
                {
                    "status": "failed",
                    "failure_stage": "downstream",
                    "error": str(error),
                }
            )
            write_metric_tsv(metric_path, base_row)
            rows.append(base_row)
            continue
        rows.append(row)

    if args.cleanup_intermediates:
        cleanup_case_intermediates(case_out, tools)
    write_rows(case_out / "decision_fidelity_summary.tsv", rows)
    return rows


def run_tool_downstream(
    args: argparse.Namespace,
    case: dict[str, str],
    design: list[dict[str, str]],
    tool: str,
    tool_out: Path,
    assembly_row: dict[str, str],
    env: dict[str, str],
    salmon_bin: Path,
    rscript: Path,
) -> dict[str, object]:
    source_assembly = Path(assembly_row["assembly"])
    if not source_assembly.is_absolute():
        source_assembly = Path.cwd() / source_assembly
    if not source_assembly.exists():
        raise FileNotFoundError(f"assembly not found: {source_assembly}")
    assembly = tool_out / "assembly.fa"
    shutil.copy2(source_assembly, assembly)

    assignments = tool_out / "record_assignments.tsv"
    assignment_metric = tool_out / "assignment_metrics.tsv"
    assignment_log = tool_out / "assignment.log"
    run_plain(
        [
            sys.executable,
            str(args.assignment_script),
            "--truth",
            case["truth"],
            "--assembly",
            str(assembly),
            "--tool",
            tool,
            "--out",
            str(assignment_metric),
            "--per-record-out",
            str(assignments),
            "-k",
            "25",
        ],
        assignment_log,
        env,
    )

    index = tool_out / "salmon_index"
    index_resource = run_timed(
        [
            str(salmon_bin),
            "index",
            "-t",
            str(assembly),
            "-i",
            str(index),
            "-k",
            "21",
            "--keepDuplicates",
            "-p",
            str(args.threads),
        ],
        tool_out / "salmon_index.log",
        env,
    )
    require_success(index_resource, "salmon_index")

    quant_root = tool_out / "quant"
    quant_seconds = 0.0
    quant_peak_rss = 0
    for sample in design:
        sample_id = sample["sample_id"]
        sample_out = quant_root / sample_id
        resource = run_timed(
            [
                str(salmon_bin),
                "quant",
                "-i",
                str(index),
                "-l",
                "A",
                "-1",
                sample["left"],
                "-2",
                sample["right"],
                "-p",
                str(args.threads),
                "--validateMappings",
                "-o",
                str(sample_out),
            ],
            tool_out / f"salmon_quant_{sample_id}.log",
            env,
        )
        require_success(resource, f"salmon_quant_{sample_id}")
        quant_seconds += float(resource["seconds"])
        quant_peak_rss = max(quant_peak_rss, int(resource.get("peak_rss_bytes") or 0))

    evaluation_metrics = tool_out / "evaluation_metrics.tsv"
    per_gene = tool_out / "per_gene_decisions.tsv"
    per_isoform = tool_out / "per_isoform_decisions.tsv"
    run_plain(
        [
            sys.executable,
            str(args.evaluation_script),
            "--tool",
            tool,
            "--truth-gene-effects",
            case["truth_gene_effects"],
            "--truth-isoform-effects",
            case["truth_isoform_effects"],
            "--design",
            case["design"],
            "--assignments",
            str(assignments),
            "--quant-dir",
            str(quant_root),
            "--rscript",
            str(rscript),
            "--outdir",
            str(tool_out / "evaluation"),
            "--out",
            str(evaluation_metrics),
            "--per-gene-out",
            str(per_gene),
            "--per-isoform-out",
            str(per_isoform),
        ],
        tool_out / "evaluation.log",
        env,
    )

    evaluation = metric_tsv_to_dict(evaluation_metrics)
    assembly_seconds = safe_float(assembly_row.get("seconds"), 0.0)
    assembly_peak = safe_int(assembly_row.get("peak_rss_bytes"), 0)
    index_seconds = float(index_resource["seconds"])
    index_peak = int(index_resource.get("peak_rss_bytes") or 0)
    deseq_seconds = safe_float(evaluation.get("deseq2_seconds"), 0.0)
    deseq_peak = safe_int(evaluation.get("deseq2_peak_rss_bytes"), 0)
    total_seconds = assembly_seconds + index_seconds + quant_seconds + deseq_seconds
    peak_rss = max(assembly_peak, index_peak, quant_peak_rss, deseq_peak)
    output_bytes, output_files = directory_stats(tool_out)
    row: dict[str, object] = {
        "case_id": case["case_id"],
        "seed": case["seed"],
        "scenario": case["scenario"],
        "tool": tool,
        "status": "ok",
        "failure_stage": "",
        "tool_version": assembly_row.get(
            "version", "truth reference" if tool == "oracle" else ""
        ),
        "assembly_seconds": format_float(assembly_seconds),
        "assembly_peak_rss_bytes": assembly_peak,
        "salmon_index_seconds": format_float(index_seconds),
        "salmon_index_peak_rss_bytes": index_peak,
        "salmon_quant_seconds": format_float(quant_seconds),
        "salmon_quant_peak_rss_bytes": quant_peak_rss,
        "end_to_end_seconds": format_float(total_seconds),
        "end_to_end_peak_rss_bytes": peak_rss,
        "decision_output_bytes": output_bytes,
        "decision_output_files": output_files,
        "assembly_records": assembly_row.get("assembly_records", ""),
        "assembly_bases": assembly_row.get("assembly_bases", ""),
        "assembly_primary_output_mode": assembly_row.get(
            "report_primary_output_mode", "oracle" if tool == "oracle" else ""
        ),
        "assembly_component_preset": assembly_row.get(
            "report_component_preset", "oracle" if tool == "oracle" else ""
        ),
        "assembly_min_count": assembly_row.get(
            "report_min_count", "oracle" if tool == "oracle" else ""
        ),
        "assembly_continuous_full_selected_min_count": assembly_row.get(
            "report_continuous_full_selected_min_count", ""
        ),
        "assembly_continuous_full_solid_decision_reason": assembly_row.get(
            "report_continuous_full_solid_decision_reason", ""
        ),
        "assembly_phase_continuous_full_ms": assembly_row.get(
            "report_phase_continuous_full_ms", ""
        ),
        "assembly_eval_full_transcript_recall": assembly_row.get(
            "eval_full_transcript_recall", ""
        ),
        "assembly_eval_partial_or_full_recall": assembly_row.get(
            "eval_partial_or_full_recall", ""
        ),
        "assembly_eval_kmer_precision": assembly_row.get("eval_kmer_precision", ""),
        "assembly_eval_kmer_recall": assembly_row.get("eval_kmer_recall", ""),
        "assembly_eval_path_chimeric_rate": assembly_row.get(
            "eval_path_chimeric_rate", ""
        ),
        "assembly_path": str(assembly),
        "per_gene_path": str(per_gene),
        "per_isoform_path": str(per_isoform),
    }
    row.update(
        {
            key: value
            for key, value in evaluation.items()
            if key not in {"tool", "status", "deseq2_seconds", "deseq2_peak_rss_bytes"}
        }
    )
    write_metric_tsv(tool_out / "decision_metrics.tsv", row)
    return row


def oracle_assembly_row(case: dict[str, str]) -> dict[str, str]:
    return {
        "tool": "oracle",
        "status": "oracle",
        "assembly": case["truth"],
        "seconds": "0",
        "peak_rss_bytes": "0",
        "version": "truth reference",
        "assembly_records": case.get("transcripts", ""),
        "assembly_bases": "",
        "eval_full_transcript_recall": "1",
        "eval_partial_or_full_recall": "1",
        "eval_kmer_precision": "1",
        "eval_kmer_recall": "1",
        "eval_path_chimeric_rate": "0",
    }


def benchmark_env(conda_prefix: Path) -> dict[str, str]:
    env = os.environ.copy()
    conda_bin = str(conda_prefix / "bin")
    path = [part for part in env.get("PATH", "").split(os.pathsep) if part]
    env["PATH"] = os.pathsep.join(
        [conda_bin] + [part for part in path if part != conda_bin]
    )
    env["CONDA_PREFIX"] = str(conda_prefix)
    env["PYTHONNOUSERSITE"] = "1"
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    return env


def parse_tools(value: str) -> list[str]:
    tools = [item.strip() for item in value.split(",") if item.strip()]
    unknown = sorted(set(tools) - (ASSEMBLER_TOOLS | {"oracle"}))
    if unknown:
        raise SystemExit(f"unknown tools: {','.join(unknown)}")
    if not tools:
        raise SystemExit("--tools must select at least one tool")
    return tools


def require_paths(paths: list[Path]) -> None:
    missing = [str(path) for path in paths if not path.exists()]
    if missing:
        raise SystemExit("missing required paths: " + ", ".join(missing))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def metric_tsv_to_dict(path: Path) -> dict[str, str]:
    rows = read_tsv(path)
    return {row["metric"]: row["value"] for row in rows}


def run_plain(cmd: list[str], log: Path, env: dict[str, str]) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        handle.write("$ " + " ".join(cmd) + "\n")
        handle.flush()
        proc = subprocess.run(
            cmd, env=env, stdout=handle, stderr=subprocess.STDOUT, text=True
        )
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}); see {log}")


def run_timed(cmd: list[str], log: Path, env: dict[str, str]) -> dict[str, object]:
    prefix = (
        ["/usr/bin/time", "-l"] if sys.platform == "darwin" else ["/usr/bin/time", "-v"]
    )
    start = time.perf_counter()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        handle.write("$ " + " ".join(prefix + cmd) + "\n")
        handle.flush()
        proc = subprocess.run(
            prefix + cmd,
            env=env,
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
        )
    return {
        "seconds": time.perf_counter() - start,
        "returncode": proc.returncode,
        "peak_rss_bytes": parse_peak_rss(log),
    }


def parse_peak_rss(log: Path) -> str:
    for line in log.read_text(errors="replace").splitlines():
        stripped = line.strip()
        if "maximum resident set size" not in stripped.lower():
            continue
        if ":" in stripped:
            return str(int(stripped.rsplit(":", 1)[-1].strip()) * 1024)
        return stripped.split()[0]
    return ""


def require_success(resource: dict[str, object], stage: str) -> None:
    if int(resource["returncode"]) != 0:
        raise RuntimeError(f"{stage} failed with return code {resource['returncode']}")


def safe_float(value: object, default: float) -> float:
    try:
        return float(str(value))
    except (TypeError, ValueError):
        return default


def safe_int(value: object, default: int) -> int:
    try:
        return int(float(str(value)))
    except (TypeError, ValueError):
        return default


def format_float(value: float) -> str:
    return f"{value:.12g}"


def directory_stats(path: Path) -> tuple[int, int]:
    total = 0
    files = 0
    for child in path.rglob("*"):
        if child.is_file():
            total += child.stat().st_size
            files += 1
    return total, files


def cleanup_case_intermediates(case_out: Path, tools: list[str]) -> None:
    assembly_run = case_out / "assembly_run"
    for name in ("trinity", "rnaspades", "rnabloom", "translig"):
        path = assembly_run / name
        if path.exists():
            shutil.rmtree(path)
    for tool in tools:
        index = case_out / tool / "salmon_index"
        if index.exists():
            shutil.rmtree(index)


def write_metric_tsv(path: Path, metrics: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in metrics.items():
            writer.writerow([key, value])


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
