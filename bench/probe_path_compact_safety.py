#!/usr/bin/env python3
"""Run path-compact preset safety probes on MinTx simulated isoform datasets."""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import time
from pathlib import Path


PRESETS = {
    "d16-density": {
        "approx_min_overlap": 10,
        "approx_max_overlap": 80,
        "approx_identity": 0.92,
        "approx_seed_k": 10,
        "revcomp_max_overlap": 120,
    },
    "d16-density-aggressive": {
        "approx_min_overlap": 6,
        "approx_max_overlap": 80,
        "approx_identity": 0.90,
        "approx_seed_k": 6,
        "revcomp_max_overlap": 120,
    },
    "d16-density-lowid088": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.88,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
    },
    "d16-density-lowid085": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
    },
    "d16-density-lowid088-pair1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.88,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
    },
    "d16-density-lowid088-pair1-below60": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.88,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 60,
    },
    "d16-density-lowid088-pair2": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.88,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 2,
    },
    "d16-density-lowid085-pair1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
    },
    "d16-density-lowid085-margin2": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "min_candidate_score_margin": 2,
    },
    "d16-density-lowid085-margin4": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "min_candidate_score_margin": 4,
    },
    "d16-density-lowid085-margin8": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "min_candidate_score_margin": 8,
    },
    "d16-density-lowid085-ncsolid1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_solid_junction_kmers": 1,
    },
    "d16-density-lowid085-ncsolid3": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_solid_junction_kmers": 3,
    },
    "d16-density-lowid085-ncsolid1-below20": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_solid_junction_kmers": 1,
        "noncompatible_solid_junction_below_overlap": 20,
    },
    "d16-density-lowid085-pair1-below20": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 20,
    },
    "d16-density-lowid085-srcbridge1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_source_bridge_support_sum": 1,
    },
    "d16-density-lowid085-srcbridge1-below20": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_source_bridge_support_sum": 1,
        "noncompatible_source_bridge_support_below_overlap": 20,
    },
    "d16-density-lowid085-srcbridgetotal10": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_max_source_bridge_support_sum": 10,
    },
    "d16-density-lowid085-srcbridgetotal11": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_max_source_bridge_support_sum": 11,
    },
    "d16-density-lowid085-srcbridgetotal14-gf080": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_max_source_bridge_support_sum": 14,
        "noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction": 0.8,
    },
    "d16-density-lowid085-srcbridgetotal14-gf095": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_max_source_bridge_support_sum": 14,
        "noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction": 0.95,
    },
    "d16-density-lowid085-risk-sgle-v1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_risk_preset": "source-graph-low-evidence-v1",
    },
    "d16-density-lowid085-risk-sgstrict-v1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_risk_preset": "source-graph-strict-low-evidence-v1",
    },
    "d16-density-lowid085-pair1-srcbridge1-below20": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 20,
        "noncompatible_min_source_bridge_support_sum": 1,
        "noncompatible_source_bridge_support_below_overlap": 20,
    },
    "d16-density-lowid085-pair1-below20-rbest": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 20,
        "noncompatible_pair_reciprocal_best": True,
    },
    "d16-density-lowid085-pair1-below20-dom02": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 20,
        "noncompatible_min_pair_dominance": 0.2,
    },
    "d16-density-lowid085-pair1-below20-dom05": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 20,
        "noncompatible_min_pair_dominance": 0.5,
    },
    "d16-density-lowid085-solidjunc1": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "min_solid_junction_kmers": 1,
    },
    "d16-density-lowid085-solidjunc3": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "min_solid_junction_kmers": 3,
    },
    "d16-density-lowid085-solidjunc-all": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "min_solid_junction_fraction": 1.0,
    },
    "d16-density-lowid085-pair1-below60": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 1,
        "noncompatible_pair_support_below_overlap": 60,
    },
    "d16-density-lowid085-pair2": {
        "approx_min_overlap": 4,
        "approx_max_overlap": 120,
        "approx_identity": 0.85,
        "approx_seed_k": 4,
        "revcomp_max_overlap": 150,
        "noncompatible_min_pair_support": 2,
    },
}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--input-template", default="work/isoform-seed{seed}")
    parser.add_argument("--seeds", default="7,11,13,17,19,23")
    parser.add_argument("--variants", default="d16-density,d16-density-aggressive")
    parser.add_argument("--eval-k", type=int, default=31)
    parser.add_argument("--counter", choices=["memory", "bucket"], default="memory")
    parser.add_argument("--minimizer-len", type=int, default=12)
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument(
        "--label-approx-candidates",
        action="store_true",
        help=(
            "Write approximate-overlap candidate TSVs, label candidate_sequence against the "
            "simulation truth FASTA, and include candidate-label summary fields."
        ),
    )
    args = parser.parse_args()

    seeds = parse_csv_ints(args.seeds)
    variants = parse_variants(args.variants)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows = []
    for seed in seeds:
        input_dir = Path(args.input_template.format(seed=seed))
        left = input_dir / "iso_1.fq"
        right = input_dir / "iso_2.fq"
        truth = input_dir / "iso.transcripts.fa"
        for variant in variants:
            run_dir = outdir / f"seed{seed}-{variant}"
            run_dir.mkdir(parents=True, exist_ok=True)
            assembly = run_dir / "mintx.fa"
            paths = run_dir / "mintx.paths.fa"
            report = run_dir / "mintx.report.tsv"
            eval_path = run_dir / "mintx.paths.eval.tsv"
            candidate_tsv = run_dir / "approx_candidates.tsv" if args.label_approx_candidates else None
            labeled_candidate_tsv = run_dir / "approx_candidates.labeled.tsv"
            candidate_summary_tsv = run_dir / "approx_candidates.labeled.summary.tsv"
            cmd = mintx_command(
                args, variant, left, right, run_dir, assembly, paths, report, candidate_tsv
            )
            result = run_command(f"seed{seed}-{variant}", cmd, run_dir)

            row = {
                "seed": seed,
                "variant": variant,
                "status": "ok" if result.returncode == 0 else "failed",
                "seconds": f"{result.seconds:.3f}",
                "peak_rss_bytes": result.peak_rss_bytes or "",
                "returncode": result.returncode,
                "command": " ".join(cmd),
            }
            if candidate_tsv is not None:
                row["approx_candidates_tsv"] = str(candidate_tsv)
                row["approx_candidates_labeled_tsv"] = str(labeled_candidate_tsv)
            row.update(prefix_keys(read_metric_tsv(report), "report_"))
            if result.returncode == 0:
                eval_result = evaluate_paths(truth, paths, eval_path, args.eval_k)
                row["path_eval_status"] = "ok" if eval_result.returncode == 0 else "failed"
                row.update(prefix_keys(read_metric_tsv(eval_path), "path_eval_"))
                if candidate_tsv is not None:
                    label_result = label_approx_candidates(
                        truth, candidate_tsv, labeled_candidate_tsv, args.eval_k
                    )
                    row["candidate_label_status"] = (
                        "ok" if label_result.returncode == 0 else "failed"
                    )
                    if label_result.returncode == 0:
                        summary_result = summarize_labeled_candidates(
                            labeled_candidate_tsv, candidate_summary_tsv
                        )
                        row["candidate_label_summary_status"] = (
                            "ok" if summary_result.returncode == 0 else "failed"
                        )
                        if summary_result.returncode == 0:
                            row.update(
                                prefix_keys(
                                    read_first_table_row(candidate_summary_tsv),
                                    "candidate_",
                                )
                            )
            rows.append(row)

    summary = outdir / "summary.tsv"
    write_summary(summary, rows)
    print(summary)
    return 0


def parse_csv_ints(value: str) -> list[int]:
    return [int(item.strip()) for item in value.split(",") if item.strip()]


def parse_variants(value: str) -> list[str]:
    variants = [item.strip() for item in value.split(",") if item.strip()]
    unknown = [variant for variant in variants if variant not in PRESETS]
    if unknown:
        raise SystemExit(f"unknown variants: {', '.join(unknown)}")
    return variants


def mintx_command(
    args: argparse.Namespace,
    variant: str,
    left: Path,
    right: Path,
    run_dir: Path,
    assembly: Path,
    paths: Path,
    report: Path,
    candidate_tsv: Path | None = None,
) -> list[str]:
    preset = PRESETS[variant]
    cmd = [
        args.mintx_bin,
        "assemble",
        "--engine", "legacy",
        "-1",
        str(left),
        "-2",
        str(right),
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
        "-k",
        "31",
        "-m",
        "1",
        "-l",
        "100",
        "-o",
        str(assembly),
        "--report",
        str(report),
        "--paths",
        str(paths),
        "--path-fill-graph",
        "--path-mode",
        "bridge-span",
        "--min-path-bridge-support",
        "5",
        "--path-max-output-bases",
        "457800",
        "--path-min-novel-kmer-fraction",
        "0.45",
        "--path-output-mode",
        "bridge-read-kmer-cover",
        "--path-read-kmer-weight-cap",
        "20",
        "--path-read-kmer-cover-candidate-limit",
        "7500",
        "--path-read-kmer-cover-record-penalty",
        "0",
        "--path-bridge-cover-tail-pure-graph-fill-max-len",
        "125",
        "--path-bridge-cover-tail-pure-graph-fill-max-mean-cov",
        "1.1",
        "--path-overlap-compact-min-overlap",
        "10",
        "--path-overlap-compact-max-overlap",
        "31",
        "--path-approx-overlap-compact-min-overlap",
        str(preset["approx_min_overlap"]),
        "--path-approx-overlap-compact-max-overlap",
        str(preset["approx_max_overlap"]),
        "--path-approx-overlap-compact-min-identity",
        str(preset["approx_identity"]),
        "--path-approx-overlap-compact-seed-k",
        str(preset["approx_seed_k"]),
        "--path-approx-overlap-compact-max-prefix-hits",
        "32",
        "--path-approx-overlap-compact-max-iterations",
        "1",
        "--path-approx-overlap-compact-min-candidate-score-margin",
        str(preset.get("min_candidate_score_margin", 0)),
        "--path-approx-overlap-compact-revcomp",
        "--path-approx-overlap-compact-revcomp-max-overlap",
        str(preset["revcomp_max_overlap"]),
        "--path-approx-overlap-compact-noncompatible-min-pair-support",
        str(preset.get("noncompatible_min_pair_support", 0)),
        "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
        str(preset.get("noncompatible_pair_support_below_overlap", 0)),
        *(
            ["--path-approx-overlap-compact-noncompatible-pair-reciprocal-best"]
            if preset.get("noncompatible_pair_reciprocal_best", False)
            else []
        ),
        "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
        str(preset.get("noncompatible_min_pair_dominance", 0.0)),
        "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
        str(preset.get("noncompatible_min_source_bridge_support_sum", 0)),
        "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
        str(preset.get("noncompatible_max_source_bridge_support_sum", 0)),
        "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
        str(preset.get("noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction", 0.0)),
        "--path-approx-overlap-compact-noncompatible-risk-preset",
        str(preset.get("noncompatible_risk_preset", "none")),
        "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
        str(preset.get("noncompatible_source_bridge_support_below_overlap", 0)),
        "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
        str(preset.get("noncompatible_min_solid_junction_kmers", 0)),
        "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
        str(preset.get("noncompatible_solid_junction_below_overlap", 0)),
        "--path-approx-overlap-compact-min-solid-junction-kmers",
        str(preset.get("min_solid_junction_kmers", 0)),
        "--path-approx-overlap-compact-min-solid-junction-fraction",
        str(preset.get("min_solid_junction_fraction", 0.0)),
        "--path-near-contained-identity",
        "0",
        "--path-near-contained-max-overhang",
        "0",
        "--path-near-contained-seed-k",
        "15",
        "--path-near-contained-max-len",
        "0",
        "--path-prune-pure-graph-fill-max-len",
        "0",
        "--path-prune-pure-graph-fill-max-mean-cov",
        "0",
        "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
        "0",
        "--path-skip-pure-graph-fill-max-len",
        "0",
        "--path-skip-pure-graph-fill-max-mean-cov",
        "0",
        "--path-graph-fill-unbridged-endpoints",
        "--path-graph-fill-reciprocal-best",
        "--path-graph-fill-max-coverage-ratio",
        "3",
        "--path-graph-fill-min-pair-support",
        "0",
        "--path-graph-fill-pair-span-bonus",
        "0",
    ]
    if candidate_tsv is not None:
        cmd.extend(["--path-approx-overlap-candidates-tsv", str(candidate_tsv)])
    return cmd


class RunResult:
    def __init__(self, seconds: float, returncode: int, peak_rss_bytes: str | None):
        self.seconds = seconds
        self.returncode = returncode
        self.peak_rss_bytes = peak_rss_bytes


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


def evaluate_paths(truth: Path, assembly: Path, out_path: Path, eval_k: int) -> subprocess.CompletedProcess[str]:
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
    log = out_path.with_suffix(".log")
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        log.write_text(proc.stdout + proc.stderr)
    return proc


def label_approx_candidates(
    truth: Path, candidates: Path, out_path: Path, eval_k: int
) -> subprocess.CompletedProcess[str]:
    cmd = [
        "python3",
        str(Path(__file__).with_name("label_approx_overlap_candidates.py")),
        "--truth",
        str(truth),
        "--candidates",
        str(candidates),
        "--out",
        str(out_path),
        "-k",
        str(eval_k),
    ]
    log = out_path.with_suffix(".log")
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        log.write_text(proc.stdout + proc.stderr)
    return proc


def summarize_labeled_candidates(
    labeled_tsv: Path, out_path: Path
) -> subprocess.CompletedProcess[str]:
    cmd = [
        "python3",
        str(Path(__file__).with_name("summarize_labeled_approx_overlap_candidates.py")),
        str(labeled_tsv),
        "--out",
        str(out_path),
    ]
    log = out_path.with_suffix(".log")
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        log.write_text(proc.stdout + proc.stderr)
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


def read_first_table_row(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return next(reader, {})


def prefix_keys(values: dict[str, str], prefix: str) -> dict[str, str]:
    return {prefix + key: value for key, value in values.items()}


def write_summary(path: Path, rows: list[dict[str, object]]) -> None:
    preferred = [
        "seed",
        "variant",
        "status",
        "path_eval_status",
        "candidate_label_status",
        "candidate_label_summary_status",
        "seconds",
        "peak_rss_bytes",
        "returncode",
        "report_phase_total_ms",
        "report_phase_write_paths_ms",
        "report_path_bases",
        "report_path_n50",
        "report_path_approx_overlap_compacted_records",
        "report_path_approx_overlap_revcomp_compacted_records",
        "report_path_approx_overlap_compact_noncompatible_min_pair_support",
        "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap",
        "report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
        "report_path_approx_overlap_compact_noncompatible_min_pair_dominance",
        "report_path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum",
        "report_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum",
        "report_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction",
        "report_path_approx_overlap_compact_noncompatible_risk_preset",
        "report_path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap",
        "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers",
        "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap",
        "report_path_approx_overlap_compact_min_candidate_score_margin",
        "report_path_approx_overlap_compact_min_solid_junction_kmers",
        "report_path_approx_overlap_compact_min_solid_junction_fraction",
        "path_eval_assembly_records",
        "path_eval_assembly_bases",
        "path_eval_kmer_recall",
        "path_eval_kmer_precision",
        "path_eval_full_transcript_kmer_recall",
        "path_eval_record_inflation",
        "path_eval_uncontained_contigs",
        "command",
        "approx_candidates_tsv",
        "approx_candidates_labeled_tsv",
        "candidate_selected",
        "candidate_selected_safe",
        "candidate_selected_unsafe",
        "candidate_selected_safe_fraction",
        "candidate_selected_unsafe_fraction",
        "candidate_selected_contained",
        "candidate_selected_kmer_supported_single_group",
        "candidate_selected_kmer_mixed",
        "candidate_selected_unsupported",
        "candidate_rule_pair0_selected_unsafe_recall",
        "candidate_rule_pair0_selected_safe_loss",
        "candidate_rule_solid_lt0p5_selected_unsafe_recall",
        "candidate_rule_solid_lt0p5_selected_safe_loss",
        "candidate_rule_pair0_and_solid_lt0p5_selected_unsafe_recall",
        "candidate_rule_pair0_and_solid_lt0p5_selected_safe_loss",
    ]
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
