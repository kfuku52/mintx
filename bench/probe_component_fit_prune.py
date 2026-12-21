#!/usr/bin/env python3
"""Sweep final component NNLS-fit pruning on simulated isoform datasets."""

from __future__ import annotations

import argparse
import csv
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--scenario-label", default="")
    parser.add_argument("--seeds", default="7,11,13,17,19,23")
    parser.add_argument("--low-fit-fractions", default="0,0.002,0.005,0.01,0.02,0.05")
    parser.add_argument("--high-residual-fractions", default="0")
    parser.add_argument("--reuse-inputs", action="store_true")
    parser.add_argument("--model", choices=["isoform"], default="isoform")
    parser.add_argument("--genes", type=int, default=12)
    parser.add_argument("--isoforms-per-gene", type=int, default=3)
    parser.add_argument("--fragments", type=int, default=30_000)
    parser.add_argument("--read-len", type=int, default=100)
    parser.add_argument("--frag-mean", type=int, default=260)
    parser.add_argument("--expression-model", choices=["uniform", "geometric"], default="uniform")
    parser.add_argument("--expression-dynamic-range", type=float, default=1.0)
    parser.add_argument(
        "--positional-bias",
        choices=["uniform", "linear-3prime", "exponential-3prime"],
        default="uniform",
    )
    parser.add_argument("--degradation-strength", type=float, default=0.0)
    parser.add_argument("--error-rate", type=float, default=0.003)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-count", type=int, default=4)
    parser.add_argument("--min-len", type=int, default=150)
    parser.add_argument("--eval-k", type=int)
    parser.add_argument("--counter", choices=["memory", "bucket"], default="memory")
    parser.add_argument("--minimizer-len", type=int, default=12)
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument(
        "--component-preset",
        choices=[
            "default",
            "auto-degraded",
            "large-clean",
            "large-recall",
            "large-skew",
            "large-degraded",
            "degraded-recall",
            "degraded-recall-aggressive",
            "degraded-recall-full-chase",
            "degraded-recall-full-chase-noisy",
        ],
        default="large-clean",
    )
    parser.add_argument("--component-output-mode", choices=["ranked", "read-kmer-cover"], default="ranked")
    parser.add_argument("--component-max-output-bases", type=int, default=0)
    parser.add_argument("--component-paths-per-component", type=int, default=10)
    parser.add_argument("--component-beam", type=int, default=64)
    parser.add_argument("--junction-min-bridge-support", type=int, default=3)
    parser.add_argument("--component-prune-fit-soft-only", action="store_true")
    parser.add_argument("--per-record-details", action="store_true")
    parser.add_argument("--revcomp-right", dest="revcomp_right", action="store_true", default=True)
    parser.add_argument("--no-revcomp-right", dest="revcomp_right", action="store_false")
    parser.add_argument(
        "--extra-assemble-args",
        default="",
        help="additional arguments appended to each mintx assemble command",
    )
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    seeds = parse_csv_ints(args.seeds)
    low_fractions = parse_csv_floats(args.low_fit_fractions)
    high_fractions = parse_csv_floats(args.high_residual_fractions)
    eval_k = args.eval_k or args.k

    rows: list[dict[str, object]] = []
    for seed in seeds:
        input_dir = outdir / "inputs" / f"seed{seed}"
        left, right, truth = prepare_input(args, seed, input_dir)
        for low_fraction in low_fractions:
            for high_fraction in high_fractions:
                variant = variant_name(low_fraction, high_fraction)
                run_dir = outdir / f"seed{seed}-{variant}"
                run_dir.mkdir(parents=True, exist_ok=True)
                assembly = run_dir / "mintx.fa"
                component_paths = run_dir / "mintx.component_paths.fa"
                confidence = run_dir / "mintx.component_confidence.tsv"
                report = run_dir / "mintx.report.tsv"
                eval_path = run_dir / "mintx.component_paths.eval.tsv"
                record_details = run_dir / "mintx.component_paths.records.tsv"
                confidence_truth = run_dir / "mintx.confidence_truth.tsv"
                confidence_truth_summary = run_dir / "mintx.confidence_truth.summary.tsv"
                cmd = mintx_command(
                    args,
                    left,
                    right,
                    run_dir,
                    assembly,
                    component_paths,
                    confidence,
                    report,
                    low_fraction,
                    high_fraction,
                )
                result = run_command(f"seed{seed}-{variant}", cmd, run_dir)
                row: dict[str, object] = {
                    "scenario": scenario_label(args),
                    "seed": seed,
                    "variant": variant,
                    "model": args.model,
                    "genes": args.genes,
                    "isoforms_per_gene": args.isoforms_per_gene,
                    "fragments": args.fragments,
                    "read_len": args.read_len,
                    "expression_model": args.expression_model,
                    "expression_dynamic_range": f"{args.expression_dynamic_range:.12g}",
                    "positional_bias": args.positional_bias,
                    "degradation_strength": f"{args.degradation_strength:.12g}",
                    "low_fit_abundance_fraction": f"{low_fraction:.12g}",
                    "high_fit_residual_fraction": f"{high_fraction:.12g}",
                    "fit_prune_soft_only": str(args.component_prune_fit_soft_only).lower(),
                    "status": "ok" if result.returncode == 0 else "failed",
                    "seconds": f"{result.seconds:.3f}",
                    "peak_rss_bytes": result.peak_rss_bytes or "",
                    "returncode": result.returncode,
                    "command": " ".join(cmd),
                }
                row.update(prefix_keys(read_metric_tsv(report), "report_"))
                if result.returncode == 0:
                    eval_result = evaluate_assembly(
                        truth,
                        component_paths,
                        eval_path,
                        eval_k,
                        record_details if args.per_record_details else None,
                    )
                    row["component_eval_status"] = "ok" if eval_result.returncode == 0 else "failed"
                    row.update(prefix_keys(read_metric_tsv(eval_path), "component_eval_"))
                    if eval_result.returncode == 0 and args.per_record_details:
                        truth_result = diagnose_confidence_truth(
                            confidence,
                            record_details,
                            confidence_truth,
                            confidence_truth_summary,
                        )
                        row["confidence_truth_status"] = (
                            "ok" if truth_result.returncode == 0 else "failed"
                        )
                        if truth_result.returncode == 0:
                            row.update(flatten_confidence_truth_summary(confidence_truth_summary))
                rows.append(row)

    summary = outdir / "summary.tsv"
    aggregate = outdir / "summary.aggregate.tsv"
    write_summary(summary, rows)
    write_aggregate(aggregate, rows)
    print(summary)
    print(aggregate)
    return 0


def parse_csv_ints(value: str) -> list[int]:
    return [int(item.strip()) for item in value.split(",") if item.strip()]


def parse_csv_floats(value: str) -> list[float]:
    return [float(item.strip()) for item in value.split(",") if item.strip()]


def prepare_input(args: argparse.Namespace, seed: int, input_dir: Path) -> tuple[Path, Path, Path]:
    prefix = input_dir / "sim"
    left = Path(f"{prefix}_1.fq")
    right = Path(f"{prefix}_2.fq")
    truth = Path(f"{prefix}.transcripts.fa")
    if args.reuse_inputs and left.exists() and right.exists() and truth.exists():
        return left, right, truth

    input_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        args.mintx_bin,
        "simulate",
        "--model",
        args.model,
        "--genes",
        str(args.genes),
        "--isoforms-per-gene",
        str(args.isoforms_per_gene),
        "--fragments",
        str(args.fragments),
        "--read-len",
        str(args.read_len),
        "--frag-mean",
        str(args.frag_mean),
        "--expression-model",
        args.expression_model,
        "--expression-dynamic-range",
        f"{args.expression_dynamic_range:.12g}",
        "--positional-bias",
        args.positional_bias,
        "--degradation-strength",
        f"{args.degradation_strength:.12g}",
        "--error-rate",
        f"{args.error_rate:.12g}",
        "--seed",
        str(seed),
        "-o",
        str(prefix),
    ]
    run_plain_command(f"simulate-seed{seed}", cmd, input_dir)
    return left, right, truth


def mintx_command(
    args: argparse.Namespace,
    left: Path,
    right: Path,
    run_dir: Path,
    assembly: Path,
    component_paths: Path,
    confidence: Path,
    report: Path,
    low_fraction: float,
    high_fraction: float,
) -> list[str]:
    cmd = [
        args.mintx_bin,
        "assemble",
        "--engine", "legacy",
        "-1",
        str(left),
        "-2",
        str(right),
        "-k",
        str(args.k),
        "-m",
        str(args.min_count),
        "-l",
        str(args.min_len),
        "--counter",
        args.counter,
        "--minimizer-len",
        str(args.minimizer_len),
        "--buckets",
        str(args.buckets),
        "--max-bucket-kmers",
        str(args.max_bucket_kmers),
        "--split-buckets",
        str(args.split_buckets),
        "--max-split-depth",
        str(args.max_split_depth),
        "--bucket-overflow",
        args.bucket_overflow,
        "--merge-fan-in",
        str(args.merge_fan_in),
        "--work-dir",
        str(run_dir / "mintx-buckets"),
        "-o",
        str(assembly),
        "--report",
        str(report),
        "--component-paths",
        str(component_paths),
        "--component-confidence",
        str(confidence),
        "--component-preset",
        args.component_preset,
        "--component-output-mode",
        args.component_output_mode,
        "--component-max-output-bases",
        str(args.component_max_output_bases),
        "--component-paths-per-component",
        str(args.component_paths_per_component),
        "--component-beam",
        str(args.component_beam),
        "--junction-min-bridge-support",
        str(args.junction_min_bridge_support),
        "--component-prune-low-fit-abundance-fraction",
        f"{low_fraction:.12g}",
        "--component-prune-high-fit-residual-fraction",
        f"{high_fraction:.12g}",
    ]
    if args.revcomp_right:
        cmd.append("--revcomp-right")
    if args.component_prune_fit_soft_only:
        cmd.append("--component-prune-fit-soft-only")
    if args.extra_assemble_args:
        cmd.extend(shlex.split(args.extra_assemble_args))
    return cmd


def variant_name(low_fraction: float, high_fraction: float) -> str:
    return f"low{float_label(low_fraction)}_resid{float_label(high_fraction)}"


def scenario_label(args: argparse.Namespace) -> str:
    if args.scenario_label:
        return args.scenario_label
    parts = [args.expression_model]
    if args.expression_model == "geometric":
        parts.append(f"range{float_label(args.expression_dynamic_range)}")
    if args.positional_bias != "uniform":
        parts.append(args.positional_bias)
        parts.append(f"deg{float_label(args.degradation_strength)}")
    return "_".join(parts)


def float_label(value: float) -> str:
    return f"{value:.12g}".replace("-", "m").replace(".", "p")


class RunResult:
    def __init__(self, seconds: float, returncode: int, peak_rss_bytes: str | None):
        self.seconds = seconds
        self.returncode = returncode
        self.peak_rss_bytes = peak_rss_bytes


def run_plain_command(name: str, cmd: list[str], outdir: Path) -> None:
    log = outdir / f"{name}.log"
    with log.open("w") as handle:
        handle.write("$ " + " ".join(cmd) + "\n")
        handle.flush()
        proc = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"{name} failed; see {log}")


def run_command(name: str, cmd: list[str], outdir: Path) -> RunResult:
    log = outdir / f"{name}.log"
    start = time.perf_counter()
    timed_cmd = time_prefix() + cmd
    with log.open("w") as handle:
        handle.write("$ " + " ".join(timed_cmd) + "\n")
        handle.flush()
        proc = subprocess.run(timed_cmd, stdout=handle, stderr=subprocess.STDOUT, text=True)
    return RunResult(time.perf_counter() - start, proc.returncode, parse_peak_rss_bytes(log))


def time_prefix() -> list[str]:
    time_bin = shutil.which("time") or "/usr/bin/time"
    if sys.platform == "darwin":
        return [time_bin, "-l"]
    return [time_bin, "-v"]


def parse_peak_rss_bytes(log: Path) -> str | None:
    text = log.read_text(errors="replace")
    for line in text.splitlines():
        stripped = line.strip()
        lower = stripped.lower()
        if "maximum resident set size" in lower and ":" in stripped:
            value_kb = stripped.rsplit(":", 1)[-1].strip()
            return str(int(value_kb) * 1024)
        if "maximum resident set size" in lower:
            return stripped.split()[0]
    return None


def evaluate_assembly(
    truth: Path,
    assembly: Path,
    out_path: Path,
    eval_k: int,
    per_record_out: Path | None = None,
) -> subprocess.CompletedProcess[str]:
    cmd = [
        "python3",
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        str(truth),
        "--assembly",
        str(assembly),
        "--out",
        str(out_path),
        "-k",
        str(eval_k),
    ]
    if per_record_out is not None:
        cmd.extend(["--per-record-out", str(per_record_out)])
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        out_path.with_suffix(".log").write_text(proc.stdout + proc.stderr)
    return proc


def diagnose_confidence_truth(
    confidence: Path,
    per_record: Path,
    out_path: Path,
    summary_path: Path,
) -> subprocess.CompletedProcess[str]:
    cmd = [
        "python3",
        str(Path(__file__).with_name("diagnose_component_confidence_truth.py")),
        "--confidence",
        str(confidence),
        "--per-record",
        str(per_record),
        "--out",
        str(out_path),
        "--summary-out",
        str(summary_path),
    ]
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        out_path.with_suffix(".log").write_text(proc.stdout + proc.stderr)
    return proc


def read_metric_tsv(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    rows = {}
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header != ["metric", "value"]:
            return {}
        for metric, value in reader:
            rows[metric] = value
    return rows


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def prefix_keys(values: dict[str, str], prefix: str) -> dict[str, str]:
    return {prefix + key: value for key, value in values.items()}


def flatten_confidence_truth_summary(path: Path) -> dict[str, str]:
    flattened = {}
    for row in read_tsv(path):
        tier = sanitize_key(row.get("tier", "unknown"))
        for key, value in row.items():
            if key == "tier":
                continue
            flattened[f"confidence_truth_{tier}_{sanitize_key(key)}"] = value
    return flattened


def sanitize_key(value: str) -> str:
    return "".join(ch if ch.isalnum() else "_" for ch in value.strip().lower()).strip("_")


def write_summary(path: Path, rows: list[dict[str, object]]) -> None:
    preferred = [
        "scenario",
        "seed",
        "variant",
        "model",
        "genes",
        "isoforms_per_gene",
        "fragments",
        "read_len",
        "expression_model",
        "expression_dynamic_range",
        "positional_bias",
        "degradation_strength",
        "low_fit_abundance_fraction",
        "high_fit_residual_fraction",
        "fit_prune_soft_only",
        "status",
        "component_eval_status",
        "confidence_truth_status",
        "seconds",
        "peak_rss_bytes",
        "returncode",
        "report_phase_total_ms",
        "report_phase_write_component_paths_ms",
        "report_component_paths",
        "report_component_path_bases",
        "report_component_path_fit_prune_low_abundance_paths",
        "report_component_path_fit_prune_high_residual_paths",
        "report_component_path_fit_prune_protected_paths",
        "report_component_path_fit_prune_tier_protected_paths",
        "report_component_path_fit_prune_soft_only",
        "report_component_path_fit_abundance_fraction_median",
        "report_component_path_fit_residual_fraction_median",
        "report_component_path_final_pair_consistency_median",
        "report_component_path_final_long_pair_rate_median",
        "confidence_truth_hard_records",
        "confidence_truth_hard_truth_contained_fraction",
        "confidence_truth_hard_uncontained_fraction",
        "confidence_truth_hard_truth_kmer_precision_median",
        "confidence_truth_hard_best_truth_kmer_coverage_median",
        "confidence_truth_hard_pair_consistency_rate_median",
        "confidence_truth_hard_fit_residual_fraction_median",
        "confidence_truth_normal_records",
        "confidence_truth_normal_truth_contained_fraction",
        "confidence_truth_normal_uncontained_fraction",
        "confidence_truth_normal_truth_kmer_precision_median",
        "confidence_truth_normal_best_truth_kmer_coverage_median",
        "confidence_truth_normal_pair_consistency_rate_median",
        "confidence_truth_normal_fit_residual_fraction_median",
        "confidence_truth_soft_records",
        "confidence_truth_soft_truth_contained_fraction",
        "confidence_truth_soft_uncontained_fraction",
        "confidence_truth_soft_truth_kmer_precision_median",
        "confidence_truth_soft_best_truth_kmer_coverage_median",
        "confidence_truth_soft_pair_consistency_rate_median",
        "confidence_truth_soft_fit_residual_fraction_median",
        "component_eval_assembly_records",
        "component_eval_assembly_bases",
        "component_eval_kmer_recall",
        "component_eval_kmer_precision",
        "component_eval_full_transcript_recall",
        "component_eval_full_transcript_kmer_recall",
        "component_eval_mean_transcript_coverage",
        "component_eval_mean_transcript_kmer_coverage",
        "component_eval_record_inflation",
        "component_eval_uncontained_contigs",
        "command",
    ]
    write_rows(path, rows, preferred)


def write_aggregate(path: Path, rows: list[dict[str, object]]) -> None:
    groups: dict[tuple[str, str, str, str, str], list[dict[str, object]]] = {}
    for row in rows:
        key = (
            str(row.get("scenario", "")),
            str(row.get("variant", "")),
            str(row.get("low_fit_abundance_fraction", "")),
            str(row.get("high_fit_residual_fraction", "")),
            str(row.get("fit_prune_soft_only", "")),
        )
        groups.setdefault(key, []).append(row)

    metrics = [
        "seconds",
        "peak_rss_bytes",
        "report_phase_total_ms",
        "report_phase_write_component_paths_ms",
        "report_component_paths",
        "report_component_path_bases",
        "report_component_path_fit_prune_low_abundance_paths",
        "report_component_path_fit_prune_high_residual_paths",
        "report_component_path_fit_prune_protected_paths",
        "report_component_path_fit_prune_tier_protected_paths",
        "report_component_path_fit_abundance_fraction_median",
        "report_component_path_fit_residual_fraction_median",
        "report_component_path_final_pair_consistency_median",
        "report_component_path_final_long_pair_rate_median",
        "confidence_truth_hard_records",
        "confidence_truth_hard_truth_contained_fraction",
        "confidence_truth_hard_uncontained_fraction",
        "confidence_truth_hard_truth_kmer_precision_median",
        "confidence_truth_hard_best_truth_kmer_coverage_median",
        "confidence_truth_hard_pair_consistency_rate_median",
        "confidence_truth_hard_fit_residual_fraction_median",
        "confidence_truth_normal_records",
        "confidence_truth_normal_truth_contained_fraction",
        "confidence_truth_normal_uncontained_fraction",
        "confidence_truth_normal_truth_kmer_precision_median",
        "confidence_truth_normal_best_truth_kmer_coverage_median",
        "confidence_truth_normal_pair_consistency_rate_median",
        "confidence_truth_normal_fit_residual_fraction_median",
        "confidence_truth_soft_records",
        "confidence_truth_soft_truth_contained_fraction",
        "confidence_truth_soft_uncontained_fraction",
        "confidence_truth_soft_truth_kmer_precision_median",
        "confidence_truth_soft_best_truth_kmer_coverage_median",
        "confidence_truth_soft_pair_consistency_rate_median",
        "confidence_truth_soft_fit_residual_fraction_median",
        "component_eval_assembly_records",
        "component_eval_assembly_bases",
        "component_eval_kmer_recall",
        "component_eval_kmer_precision",
        "component_eval_full_transcript_recall",
        "component_eval_full_transcript_kmer_recall",
        "component_eval_mean_transcript_coverage",
        "component_eval_mean_transcript_kmer_coverage",
        "component_eval_record_inflation",
        "component_eval_uncontained_contigs",
    ]
    aggregate_rows: list[dict[str, object]] = []
    for (scenario, variant, low_fraction, high_fraction, soft_only), group_rows in sorted(
        groups.items()
    ):
        first = group_rows[0]
        row: dict[str, object] = {
            "scenario": scenario,
            "variant": variant,
            "model": first.get("model", ""),
            "genes": first.get("genes", ""),
            "isoforms_per_gene": first.get("isoforms_per_gene", ""),
            "fragments": first.get("fragments", ""),
            "read_len": first.get("read_len", ""),
            "expression_model": first.get("expression_model", ""),
            "expression_dynamic_range": first.get("expression_dynamic_range", ""),
            "positional_bias": first.get("positional_bias", ""),
            "degradation_strength": first.get("degradation_strength", ""),
            "low_fit_abundance_fraction": low_fraction,
            "high_fit_residual_fraction": high_fraction,
            "fit_prune_soft_only": soft_only,
            "runs": len(group_rows),
            "ok_runs": sum(1 for item in group_rows if item.get("status") == "ok"),
            "component_eval_ok_runs": sum(
                1 for item in group_rows if item.get("component_eval_status") == "ok"
            ),
            "confidence_truth_ok_runs": sum(
                1 for item in group_rows if item.get("confidence_truth_status") == "ok"
            ),
        }
        for metric in metrics:
            values = [value for item in group_rows if (value := numeric(item.get(metric))) is not None]
            if not values:
                continue
            row[f"{metric}_mean"] = f"{sum(values) / len(values):.12g}"
            row[f"{metric}_min"] = f"{min(values):.12g}"
            row[f"{metric}_max"] = f"{max(values):.12g}"
        aggregate_rows.append(row)

    preferred = [
        "scenario",
        "variant",
        "model",
        "genes",
        "isoforms_per_gene",
        "fragments",
        "read_len",
        "expression_model",
        "expression_dynamic_range",
        "positional_bias",
        "degradation_strength",
        "low_fit_abundance_fraction",
        "high_fit_residual_fraction",
        "fit_prune_soft_only",
        "runs",
        "ok_runs",
        "component_eval_ok_runs",
        "confidence_truth_ok_runs",
    ]
    for metric in metrics:
        preferred.extend([f"{metric}_mean", f"{metric}_min", f"{metric}_max"])
    write_rows(path, aggregate_rows, preferred)


def numeric(value: object) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def write_rows(path: Path, rows: list[dict[str, object]], preferred: list[str]) -> None:
    all_keys = set().union(*(row.keys() for row in rows)) if rows else set()
    fieldnames = [key for key in preferred if key in all_keys]
    fieldnames.extend(sorted(all_keys.difference(fieldnames)))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


if __name__ == "__main__":
    raise SystemExit(main())
