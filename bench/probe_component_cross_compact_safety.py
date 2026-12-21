#!/usr/bin/env python3
"""Probe safety of component approximate-overlap compaction across components."""

from __future__ import annotations

import argparse
import csv
import random
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--seeds", default="17,19,23")
    parser.add_argument("--variants", default="same,cross")
    parser.add_argument("--reuse-inputs", action="store_true")
    parser.add_argument("--trap-pairs", type=int, default=8)
    parser.add_argument("--body-len", type=int, default=260)
    parser.add_argument("--overlap-len", type=int, default=16)
    parser.add_argument("--fragments", type=int, default=12000)
    parser.add_argument("--read-len", type=int, default=100)
    parser.add_argument("--frag-mean", type=int, default=220)
    parser.add_argument("--error-rate", type=float, default=0.001)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-count", type=int, default=2)
    parser.add_argument("--min-len", type=int, default=80)
    parser.add_argument("--eval-k", type=int)
    parser.add_argument("--record-kmer-hit-min-fraction", type=float, default=0.20)
    parser.add_argument("--counter", choices=["memory", "bucket"], default="bucket")
    parser.add_argument("--minimizer-len", type=int, default=12)
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument("--component-output-mode", choices=["ranked", "read-kmer-cover"], default="ranked")
    parser.add_argument("--component-max-output-bases", type=int, default=0)
    parser.add_argument("--component-approx-min-overlap", type=int, default=10)
    parser.add_argument("--component-approx-max-overlap", type=int, default=24)
    parser.add_argument("--component-approx-min-identity", type=float, default=0.90)
    parser.add_argument("--component-approx-seed-k", type=int, default=6)
    parser.add_argument("--component-approx-max-prefix-hits", type=int, default=32)
    parser.add_argument("--component-approx-max-iterations", type=int, default=1)
    parser.add_argument("--component-approx-cross-min-pair-support", type=int, default=0)
    parser.add_argument(
        "--extra-assemble-args",
        default="",
        help="additional argument string appended to each mintx assemble command",
    )
    args = parser.parse_args()

    validate_args(args, parser)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    seeds = parse_csv_ints(args.seeds)
    variants = parse_variants(args.variants)
    eval_k = args.eval_k or args.k

    rows: list[dict[str, object]] = []
    for seed in seeds:
        input_dir = outdir / "inputs" / f"seed{seed}"
        left, right, truth = prepare_input(args, seed, input_dir)
        for variant in variants:
            run_dir = outdir / f"seed{seed}-{variant}"
            run_dir.mkdir(parents=True, exist_ok=True)
            assembly = run_dir / "mintx.fa"
            component_paths = run_dir / "mintx.component_paths.fa"
            report = run_dir / "mintx.report.tsv"
            eval_path = run_dir / "mintx.component_paths.eval.tsv"
            record_details = run_dir / "mintx.component_paths.records.tsv"
            cmd = mintx_command(
                args, variant, left, right, run_dir, assembly, component_paths, report
            )
            result = run_command(f"seed{seed}-{variant}", cmd, run_dir)

            row: dict[str, object] = {
                "scenario": "terminal_overlap_trap",
                "seed": seed,
                "variant": variant,
                "trap_pairs": args.trap_pairs,
                "body_len": args.body_len,
                "overlap_len": args.overlap_len,
                "fragments": args.fragments,
                "read_len": args.read_len,
                "component_approx_cross_min_pair_support": args.component_approx_cross_min_pair_support,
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
                    record_details,
                    args.record_kmer_hit_min_fraction,
                )
                row["component_eval_status"] = "ok" if eval_result.returncode == 0 else "failed"
                row.update(prefix_keys(read_metric_tsv(eval_path), "component_eval_"))
                if record_details.exists():
                    row["component_eval_per_record"] = str(record_details)
            rows.append(row)

    summary = outdir / "summary.tsv"
    aggregate = outdir / "summary.aggregate.tsv"
    write_summary(summary, rows)
    write_aggregate(aggregate, rows)
    print(summary)
    print(aggregate)
    return 0


def validate_args(args: argparse.Namespace, parser: argparse.ArgumentParser) -> None:
    if args.trap_pairs <= 0:
        parser.error("--trap-pairs must be greater than zero")
    if args.body_len <= args.read_len:
        parser.error("--body-len should be greater than --read-len")
    if args.overlap_len <= 0:
        parser.error("--overlap-len must be greater than zero")
    if args.overlap_len >= args.k:
        parser.error("--overlap-len should be less than -k to keep trap genes component-separated")
    if args.component_approx_min_overlap > args.component_approx_max_overlap:
        parser.error("--component-approx-min-overlap must be <= --component-approx-max-overlap")
    if args.component_approx_cross_min_pair_support < 0:
        parser.error("--component-approx-cross-min-pair-support must be non-negative")
    if not (0.0 <= args.record_kmer_hit_min_fraction <= 1.0):
        parser.error("--record-kmer-hit-min-fraction must be between 0 and 1")


def parse_csv_ints(value: str) -> list[int]:
    return [int(item.strip()) for item in value.split(",") if item.strip()]


def parse_variants(value: str) -> list[str]:
    variants = [item.strip() for item in value.split(",") if item.strip()]
    unknown = [variant for variant in variants if variant not in {"same", "cross"}]
    if unknown:
        raise SystemExit(f"unknown variants: {', '.join(unknown)}")
    return variants


def prepare_input(args: argparse.Namespace, seed: int, input_dir: Path) -> tuple[Path, Path, Path]:
    prefix = input_dir / "sim"
    left = Path(f"{prefix}_1.fq")
    right = Path(f"{prefix}_2.fq")
    truth = Path(f"{prefix}.transcripts.fa")
    if args.reuse_inputs and left.exists() and right.exists() and truth.exists():
        return left, right, truth

    input_dir.mkdir(parents=True, exist_ok=True)
    transcript_fasta = input_dir / "terminal_overlap_truth.fa"
    gene_map = input_dir / "gene_map.tsv"
    expression = input_dir / "expression.tsv"
    write_terminal_overlap_truth(
        transcript_fasta,
        gene_map,
        expression,
        seed,
        args.trap_pairs,
        args.body_len,
        args.overlap_len,
    )
    cmd = [
        args.mintx_bin,
        "simulate",
        "-o",
        str(prefix),
        "--transcript-fasta",
        str(transcript_fasta),
        "--gene-map",
        str(gene_map),
        "--expression-tsv",
        str(expression),
        "--fragments",
        str(args.fragments),
        "--read-len",
        str(args.read_len),
        "--frag-mean",
        str(args.frag_mean),
        "--error-rate",
        f"{args.error_rate:.12g}",
        "--seed",
        str(seed),
    ]
    run_plain_command(f"simulate-seed{seed}", cmd, input_dir)
    return left, right, truth


def write_terminal_overlap_truth(
    fasta: Path,
    gene_map: Path,
    expression: Path,
    seed: int,
    trap_pairs: int,
    body_len: int,
    overlap_len: int,
) -> None:
    rng = random.Random(seed)
    seen = set()
    with fasta.open("w") as fasta_handle, gene_map.open("w") as map_handle, expression.open(
        "w"
    ) as expr_handle:
        map_handle.write("transcript_id\tgene_id\tcopy_group\n")
        expr_handle.write("transcript_id\texpression_weight\n")
        for pair in range(1, trap_pairs + 1):
            overlap = unique_dna(rng, overlap_len, seen)
            left = unique_dna(rng, body_len, seen | {overlap})
            right = unique_dna(rng, body_len, seen | {overlap, left})
            seen.update({overlap, left, right})
            tx_left = f"trap{pair}a"
            tx_right = f"trap{pair}b"
            fasta_handle.write(f">{tx_left}\n{left}{overlap}\n")
            fasta_handle.write(f">{tx_right}\n{overlap}{right}\n")
            map_handle.write(f"{tx_left}\tgene{pair}a\tcopy{pair}a\n")
            map_handle.write(f"{tx_right}\tgene{pair}b\tcopy{pair}b\n")
            expr_handle.write(f"{tx_left}\t1\n{tx_right}\t1\n")


def unique_dna(rng: random.Random, length: int, banned: set[str]) -> str:
    alphabet = "ACGT"
    for _ in range(10_000):
        seq = "".join(rng.choice(alphabet) for _ in range(length))
        if all(item not in seq for item in banned):
            return seq
    raise RuntimeError("failed to generate unique DNA sequence")


def mintx_command(
    args: argparse.Namespace,
    variant: str,
    left: Path,
    right: Path,
    run_dir: Path,
    assembly: Path,
    component_paths: Path,
    report: Path,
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
        "--component-output-mode",
        args.component_output_mode,
        "--component-max-output-bases",
        str(args.component_max_output_bases),
        "--component-approx-overlap-compact-min-overlap",
        str(args.component_approx_min_overlap),
        "--component-approx-overlap-compact-max-overlap",
        str(args.component_approx_max_overlap),
        "--component-approx-overlap-compact-min-identity",
        f"{args.component_approx_min_identity:.12g}",
        "--component-approx-overlap-compact-seed-k",
        str(args.component_approx_seed_k),
        "--component-approx-overlap-compact-max-prefix-hits",
        str(args.component_approx_max_prefix_hits),
        "--component-approx-overlap-compact-max-iterations",
        str(args.component_approx_max_iterations),
        "--component-approx-overlap-compact-cross-min-pair-support",
        str(args.component_approx_cross_min_pair_support),
    ]
    if variant == "cross":
        cmd.append("--component-approx-overlap-compact-cross-component")
    if args.extra_assemble_args:
        cmd.extend(shlex.split(args.extra_assemble_args))
    return cmd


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
    per_record_out: Path,
    record_kmer_hit_min_fraction: float,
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
        "--per-record-out",
        str(per_record_out),
        "--record-kmer-hit-min-fraction",
        f"{record_kmer_hit_min_fraction:.12g}",
        "-k",
        str(eval_k),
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


def prefix_keys(values: dict[str, str], prefix: str) -> dict[str, str]:
    return {prefix + key: value for key, value in values.items()}


def write_summary(path: Path, rows: list[dict[str, object]]) -> None:
    preferred = [
        "scenario",
        "seed",
        "variant",
        "trap_pairs",
        "body_len",
        "overlap_len",
        "fragments",
        "read_len",
        "component_approx_cross_min_pair_support",
        "status",
        "component_eval_status",
        "seconds",
        "peak_rss_bytes",
        "returncode",
        "report_component_paths",
        "report_component_path_bases",
        "report_component_path_approx_overlap_compacted_paths",
        "report_component_path_approx_overlap_compact_cross_component",
        "report_component_path_approx_overlap_compact_cross_min_pair_support",
        "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_final_pair_consistency_median",
        "report_component_path_final_long_pair_rate_median",
        "component_eval_assembly_records",
        "component_eval_assembly_bases",
        "component_eval_kmer_recall",
        "component_eval_kmer_precision",
        "component_eval_path_chimeric_records",
        "component_eval_path_chimeric_rate",
        "component_eval_kmer_multi_gene_records",
        "component_eval_kmer_multi_gene_record_fraction",
        "component_eval_kmer_multi_copy_group_records",
        "component_eval_kmer_multi_copy_group_record_fraction",
        "component_eval_kmer_chimeric_candidate_records",
        "component_eval_kmer_chimeric_candidate_record_fraction",
        "component_eval_full_transcript_recall",
        "component_eval_full_transcript_kmer_recall",
        "component_eval_per_record",
        "command",
    ]
    write_rows(path, rows, preferred)


def write_aggregate(path: Path, rows: list[dict[str, object]]) -> None:
    groups: dict[str, list[dict[str, object]]] = {}
    for row in rows:
        groups.setdefault(str(row.get("variant", "")), []).append(row)

    metrics = [
        "seconds",
        "peak_rss_bytes",
        "report_component_paths",
        "report_component_path_bases",
        "report_component_path_approx_overlap_compacted_paths",
        "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_final_pair_consistency_median",
        "report_component_path_final_long_pair_rate_median",
        "component_eval_assembly_records",
        "component_eval_assembly_bases",
        "component_eval_kmer_recall",
        "component_eval_kmer_precision",
        "component_eval_path_chimeric_records",
        "component_eval_path_chimeric_rate",
        "component_eval_kmer_multi_gene_records",
        "component_eval_kmer_multi_gene_record_fraction",
        "component_eval_kmer_multi_copy_group_records",
        "component_eval_kmer_multi_copy_group_record_fraction",
        "component_eval_kmer_chimeric_candidate_records",
        "component_eval_kmer_chimeric_candidate_record_fraction",
        "component_eval_full_transcript_recall",
        "component_eval_full_transcript_kmer_recall",
    ]
    aggregate_rows = []
    for variant, group_rows in sorted(groups.items()):
        aggregate: dict[str, object] = {
            "variant": variant,
            "runs": len(group_rows),
            "ok_runs": sum(row.get("status") == "ok" for row in group_rows),
            "component_eval_ok_runs": sum(
                row.get("component_eval_status") == "ok" for row in group_rows
            ),
            "report_component_path_approx_overlap_compact_cross_component": first_nonempty(
                group_rows, "report_component_path_approx_overlap_compact_cross_component"
            ),
        }
        for metric in metrics:
            values = [value for row in group_rows if (value := numeric(row.get(metric))) is not None]
            if values:
                aggregate[f"{metric}_mean"] = sum(values) / len(values)
                aggregate[f"{metric}_min"] = min(values)
                aggregate[f"{metric}_max"] = max(values)
        aggregate_rows.append(aggregate)

    preferred = [
        "variant",
        "runs",
        "ok_runs",
        "component_eval_ok_runs",
        "report_component_path_approx_overlap_compact_cross_component",
    ]
    for metric in metrics:
        preferred.extend([f"{metric}_mean", f"{metric}_min", f"{metric}_max"])
    write_rows(path, aggregate_rows, preferred)


def first_nonempty(rows: list[dict[str, object]], key: str) -> str:
    for row in rows:
        value = row.get(key)
        if value not in (None, ""):
            return str(value)
    return ""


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
