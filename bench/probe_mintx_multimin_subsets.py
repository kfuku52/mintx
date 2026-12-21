#!/usr/bin/env python3
"""Sweep MinTx multi-min-count subsets and summarize speed/quality tradeoffs."""

from __future__ import annotations

import argparse
import csv
import itertools
import subprocess
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
COMPARE_SCRIPT = SCRIPT_DIR / "compare.py"

SUMMARY_FIELDS = [
    "subset",
    "subset_size",
    "status",
    "returncode",
    "seconds",
    "seconds_vs_full",
    "peak_rss_bytes",
    "rss_vs_full",
    "eval_full_interval_or_truth_contained_recall",
    "full_recall_delta",
    "eval_kmer_precision",
    "kmer_precision_delta",
    "eval_uncontained_contigs",
    "uncontained_delta",
    "eval_record_inflation",
    "eval_base_inflation",
    "report_multimin_internal_seconds_sum",
    "report_multimin_input_records",
    "report_multimin_output_records",
    "output_records_vs_full",
    "report_multimin_output_bases",
    "output_bases_vs_full",
    "report_multimin_output_records_by_count",
    "report_multimin_output_bases_by_count",
    "report_multimin_contained_filtered_records_by_count",
    "report_multimin_terminal_trimmed_records_by_count",
    "report_multimin_terminal_trimmed_bases_by_count",
    "summary_path",
    "contribution_path",
]

COMMAND_FIELDS = ["subset", "returncode", "outdir", "command"]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--truth", help="optional truth transcript FASTA for simulated-data evaluation")
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--eval-k", type=int)
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--counts", default="3,4,5,6")
    parser.add_argument(
        "--subset",
        action="append",
        help="explicit comma-separated subset; may be repeated and overrides --subset-mode",
    )
    parser.add_argument(
        "--subset-mode",
        choices=["all", "adjacent", "leave-one-out"],
        default="all",
        help="subset generator used when --subset is not supplied",
    )
    parser.add_argument("--min-subset-size", type=int, default=1)
    parser.add_argument(
        "--max-subset-size",
        type=int,
        default=0,
        help="0 means all requested counts",
    )
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--k", type=int, default=31)
    parser.add_argument("--merge-min-len", type=int, default=500)
    parser.add_argument(
        "--drop-contained",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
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
    parser.add_argument(
        "--terminal-trim-weak-kmers",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument("--terminal-trim-k", type=int, default=31)
    parser.add_argument("--terminal-trim-scan-kmers", type=int, default=64)
    parser.add_argument("--terminal-trim-min-run", type=int, default=2)
    parser.add_argument("--terminal-trim-count-slack", type=int, default=1)
    parser.add_argument(
        "--multimin-jobs",
        type=int,
        default=1,
        help="jobs passed to each mintx_multimin run",
    )
    parser.add_argument("--counter", choices=["memory", "bucket"], default="memory")
    parser.add_argument("--minimizer-len", type=int, default=12)
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument(
        "--reuse-existing",
        action="store_true",
        help="reuse an existing per-subset summary.tsv instead of rerunning compare.py",
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    counts = parse_counts(args.counts)
    subsets = parse_requested_subsets(args, counts)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, str]] = []
    command_rows: list[dict[str, str]] = []
    for subset in subsets:
        subset_label = format_subset(subset)
        run_dir = outdir / f"counts_{subset_label.replace(',', '_')}"
        cmd = build_compare_cmd(args, subset, run_dir)
        command_rows.append(
            {
                "subset": subset_label,
                "returncode": "",
                "outdir": str(run_dir),
                "command": " ".join(cmd),
            }
        )
        if args.dry_run:
            rows.append(
                {
                    "subset": subset_label,
                    "subset_size": str(len(subset)),
                    "status": "dry_run",
                    "returncode": "",
                    "summary_path": str(run_dir / "summary.tsv"),
                    "contribution_path": str(run_dir / "mintx_multimin.contribution.tsv"),
                }
            )
            continue
        if args.reuse_existing and (run_dir / "summary.tsv").exists():
            command_rows[-1]["returncode"] = "reused"
            rows.append(read_result_row(run_dir, subset, 0))
            continue

        proc = subprocess.run(cmd, text=True)
        command_rows[-1]["returncode"] = str(proc.returncode)
        rows.append(read_result_row(run_dir, subset, proc.returncode))

    add_full_subset_deltas(rows, counts)
    write_tsv(outdir / "subset_summary.tsv", rows, SUMMARY_FIELDS)
    write_tsv(outdir / "subset_commands.tsv", command_rows, COMMAND_FIELDS)
    print(outdir / "subset_summary.tsv")
    return 1 if any(row.get("status") == "failed" for row in rows) else 0


def parse_counts(value: str) -> list[int]:
    counts = [int(item.strip()) for item in value.split(",") if item.strip()]
    if not counts:
        raise SystemExit("--counts must contain at least one integer")
    if any(count < 1 for count in counts):
        raise SystemExit("--counts entries must be positive")
    return sorted(dict.fromkeys(counts))


def parse_requested_subsets(args: argparse.Namespace, counts: list[int]) -> list[tuple[int, ...]]:
    if args.subset:
        subsets = [tuple(parse_counts(value)) for value in args.subset]
    else:
        subsets = generate_subsets(
            counts,
            args.subset_mode,
            args.min_subset_size,
            args.max_subset_size,
        )
    valid = set(counts)
    for subset in subsets:
        if any(count not in valid for count in subset):
            raise SystemExit(f"subset {format_subset(subset)} is not contained in --counts")
    return unique_subsets(subsets)


def generate_subsets(
    counts: list[int],
    mode: str,
    min_size: int,
    max_size: int,
) -> list[tuple[int, ...]]:
    if min_size < 1:
        raise SystemExit("--min-subset-size must be at least 1")
    if max_size <= 0:
        max_size = len(counts)
    max_size = min(max_size, len(counts))
    if min_size > max_size:
        raise SystemExit("--min-subset-size cannot exceed --max-subset-size")

    subsets: list[tuple[int, ...]] = []
    if mode == "all":
        for size in range(min_size, max_size + 1):
            subsets.extend(itertools.combinations(counts, size))
    elif mode == "adjacent":
        for size in range(min_size, max_size + 1):
            for start in range(0, len(counts) - size + 1):
                subsets.append(tuple(counts[start : start + size]))
    elif mode == "leave-one-out":
        full = tuple(counts)
        if min_size <= len(full) <= max_size:
            subsets.append(full)
        for idx in range(len(counts)):
            subset = tuple(count for pos, count in enumerate(counts) if pos != idx)
            if min_size <= len(subset) <= max_size:
                subsets.append(subset)
    else:
        raise SystemExit(f"unknown subset mode: {mode}")
    return unique_subsets(subsets)


def unique_subsets(subsets: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    seen: set[tuple[int, ...]] = set()
    unique: list[tuple[int, ...]] = []
    for subset in subsets:
        subset = tuple(sorted(dict.fromkeys(subset)))
        if subset and subset not in seen:
            seen.add(subset)
            unique.append(subset)
    return unique


def build_compare_cmd(
    args: argparse.Namespace,
    subset: tuple[int, ...],
    run_dir: Path,
) -> list[str]:
    cmd = [
        "python3",
        str(COMPARE_SCRIPT),
        "--left",
        args.left,
        "--outdir",
        str(run_dir),
        "--mintx-bin",
        args.mintx_bin,
        "--tools",
        "mintx_multimin",
        "--threads",
        str(args.threads),
        "--mintx-multimin-counts",
        format_subset(subset),
        "--mintx-multimin-k",
        str(args.k),
        "--mintx-multimin-merge-min-len",
        str(args.merge_min_len),
        "--mintx-multimin-component-preset",
        args.component_preset,
        "--mintx-multimin-terminal-trim-k",
        str(args.terminal_trim_k),
        "--mintx-multimin-terminal-trim-scan-kmers",
        str(args.terminal_trim_scan_kmers),
        "--mintx-multimin-terminal-trim-min-run",
        str(args.terminal_trim_min_run),
        "--mintx-multimin-terminal-trim-count-slack",
        str(args.terminal_trim_count_slack),
        "--mintx-multimin-jobs",
        str(args.multimin_jobs),
        "--mintx-counter",
        args.counter,
        "--mintx-minimizer-len",
        str(args.minimizer_len),
        "--mintx-buckets",
        str(args.buckets),
        "--mintx-max-bucket-kmers",
        str(args.max_bucket_kmers),
        "--mintx-split-buckets",
        str(args.split_buckets),
        "--mintx-max-split-depth",
        str(args.max_split_depth),
        "--mintx-bucket-overflow",
        args.bucket_overflow,
        "--mintx-merge-fan-in",
        str(args.merge_fan_in),
    ]
    if args.right:
        cmd.extend(["--right", args.right])
    if args.truth:
        cmd.extend(["--truth", args.truth])
    if args.eval_k:
        cmd.extend(["--eval-k", str(args.eval_k)])
    if args.revcomp_left:
        cmd.append("--mintx-revcomp-left")
    if args.revcomp_right:
        cmd.append("--mintx-revcomp-right")
    cmd.append("--mintx-multimin-drop-contained" if args.drop_contained else "--no-mintx-multimin-drop-contained")
    cmd.append(
        "--mintx-multimin-terminal-trim-weak-kmers"
        if args.terminal_trim_weak_kmers
        else "--no-mintx-multimin-terminal-trim-weak-kmers"
    )
    return cmd


def read_result_row(run_dir: Path, subset: tuple[int, ...], returncode: int) -> dict[str, str]:
    row = {
        "subset": format_subset(subset),
        "subset_size": str(len(subset)),
        "returncode": str(returncode),
        "summary_path": str(run_dir / "summary.tsv"),
        "contribution_path": str(run_dir / "mintx_multimin.contribution.tsv"),
    }
    if returncode != 0:
        row["status"] = "failed"
        return row
    summary_path = run_dir / "summary.tsv"
    if not summary_path.exists():
        row["status"] = "failed"
        return row
    with summary_path.open(newline="") as handle:
        try:
            summary = next(csv.DictReader(handle, delimiter="\t"))
        except StopIteration:
            row["status"] = "failed"
            return row
    row["status"] = summary.get("status", "")
    for field in SUMMARY_FIELDS:
        if field in row:
            continue
        if field in summary:
            row[field] = summary[field]
    return row


def add_full_subset_deltas(rows: list[dict[str, str]], counts: list[int]) -> None:
    full_label = format_subset(tuple(counts))
    full = next((row for row in rows if row.get("subset") == full_label), None)
    if full is None:
        return
    add_delta(rows, full, "eval_full_interval_or_truth_contained_recall", "full_recall_delta")
    add_delta(rows, full, "eval_kmer_precision", "kmer_precision_delta")
    add_delta(rows, full, "eval_uncontained_contigs", "uncontained_delta")
    add_ratio(rows, full, "seconds", "seconds_vs_full")
    add_ratio(rows, full, "peak_rss_bytes", "rss_vs_full")
    add_ratio(rows, full, "report_multimin_output_records", "output_records_vs_full")
    add_ratio(rows, full, "report_multimin_output_bases", "output_bases_vs_full")


def add_delta(
    rows: list[dict[str, str]],
    baseline: dict[str, str],
    metric: str,
    output: str,
) -> None:
    base = parse_float(baseline.get(metric, ""))
    if base is None:
        return
    for row in rows:
        value = parse_float(row.get(metric, ""))
        if value is not None:
            row[output] = format_number(value - base)


def add_ratio(
    rows: list[dict[str, str]],
    baseline: dict[str, str],
    metric: str,
    output: str,
) -> None:
    base = parse_float(baseline.get(metric, ""))
    if base in (None, 0.0):
        return
    for row in rows:
        value = parse_float(row.get(metric, ""))
        if value is not None:
            row[output] = format_number(value / base)


def parse_float(value: str | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def format_number(value: float) -> str:
    return f"{value:.12g}"


def format_subset(subset: tuple[int, ...]) -> str:
    return ",".join(str(count) for count in subset)


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
