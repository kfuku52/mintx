#!/usr/bin/env python3
"""Sweep native MinTx component weak-terminal trimming settings."""

from __future__ import annotations

import argparse
import csv
import itertools
import shlex
import subprocess
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
COMPARE_SCRIPT = SCRIPT_DIR / "compare.py"

TERMINAL_TRIM_PRESETS = {
    "degraded-clean": {
        "weak_kmers": True,
        "scan_kmers": 64,
        "min_run": 2,
        "count_slack": 0,
        "max_bases": 16,
    },
}

SUMMARY_FIELDS = [
    "variant",
    "terminal_trim_preset",
    "terminal_trim_weak_kmers",
    "scan_kmers",
    "min_run",
    "count_slack",
    "max_bases",
    "status",
    "returncode",
    "seconds",
    "seconds_vs_baseline",
    "peak_rss_bytes",
    "rss_vs_baseline",
    "assembly_records",
    "assembly_records_vs_baseline",
    "assembly_bases",
    "assembly_bases_vs_baseline",
    "eval_status",
    "eval_path_exact_recall",
    "eval_path_exact_recall_delta",
    "eval_path_full_recall",
    "eval_path_full_recall_delta",
    "eval_full_interval_or_truth_contained_recall",
    "eval_full_interval_or_truth_contained_recall_delta",
    "eval_kmer_precision",
    "eval_kmer_precision_delta",
    "eval_uncontained_contigs",
    "eval_uncontained_contigs_delta",
    "eval_record_inflation",
    "eval_record_inflation_delta",
    "eval_path_chimeric_rate",
    "eval_path_chimeric_rate_delta",
    "remap_status",
    "remap_overall_alignment_rate",
    "remap_overall_alignment_rate_delta",
    "remap_per_nonredundant_mbase",
    "remap_per_nonredundant_mbase_delta",
    "report_component_path_terminal_trimmed_paths",
    "report_component_path_terminal_trimmed_bases",
    "quality_pass",
    "resource_pass",
    "summary_path",
    "command",
]

COMMAND_FIELDS = ["variant", "returncode", "outdir", "command"]

DELTA_METRICS = [
    "eval_path_exact_recall",
    "eval_path_full_recall",
    "eval_full_interval_or_truth_contained_recall",
    "eval_kmer_precision",
    "eval_uncontained_contigs",
    "eval_record_inflation",
    "eval_path_chimeric_rate",
    "remap_overall_alignment_rate",
    "remap_per_nonredundant_mbase",
]

RATIO_METRICS = [
    ("seconds", "seconds_vs_baseline"),
    ("peak_rss_bytes", "rss_vs_baseline"),
    ("assembly_records", "assembly_records_vs_baseline"),
    ("assembly_bases", "assembly_bases_vs_baseline"),
]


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
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--read-remap", action="store_true")
    parser.add_argument("--per-transcript-details", action="store_true")
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("-k", type=int, default=31)
    parser.add_argument("--min-count", type=int, default=6)
    parser.add_argument("--min-len", type=int, default=200)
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
        default="large-degraded",
    )
    parser.add_argument("--scan-kmers", default="64")
    parser.add_argument("--min-runs", default="2")
    parser.add_argument("--count-slacks", default="0,1,2")
    parser.add_argument("--max-bases", default="8,16,32")
    parser.add_argument(
        "--include-preset",
        action="append",
        choices=sorted(TERMINAL_TRIM_PRESETS),
        default=[],
        help="also run a named component-terminal-trim preset; may be repeated",
    )
    parser.add_argument("--no-baseline", action="store_true")
    parser.add_argument("--reuse-existing", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument(
        "--extra-compare-args",
        default="",
        help="additional arguments appended to each bench/compare.py command",
    )
    parser.add_argument("--max-full-recall-loss", type=float, default=0.0)
    parser.add_argument("--max-kmer-precision-loss", type=float, default=0.0)
    parser.add_argument("--max-uncontained-increase", type=float, default=0.0)
    parser.add_argument("--max-chimeric-rate-increase", type=float, default=0.0)
    parser.add_argument("--max-seconds-ratio", type=float, default=1.10)
    parser.add_argument("--max-rss-ratio", type=float, default=1.05)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    variants = trim_variants(
        parse_csv_ints(args.scan_kmers),
        parse_csv_ints(args.min_runs),
        parse_csv_ints(args.count_slacks),
        parse_csv_ints(args.max_bases),
        include_baseline=not args.no_baseline,
        include_presets=args.include_preset,
    )

    rows: list[dict[str, str]] = []
    command_rows: list[dict[str, str]] = []
    for variant in variants:
        run_dir = outdir / variant.label
        cmd = build_compare_cmd(args, variant, run_dir)
        command_rows.append(
            {
                "variant": variant.label,
                "returncode": "",
                "outdir": str(run_dir),
                "command": " ".join(cmd),
            }
        )
        if args.dry_run:
            row = variant_row(variant)
            row.update(
                {
                    "status": "dry_run",
                    "returncode": "",
                    "summary_path": str(run_dir / "summary.tsv"),
                    "command": " ".join(cmd),
                }
            )
            rows.append(row)
            continue
        if args.reuse_existing and (run_dir / "summary.tsv").exists():
            command_rows[-1]["returncode"] = "reused"
            rows.append(read_result_row(run_dir, variant, "reused", cmd))
            continue

        run_dir.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(cmd, text=True)
        command_rows[-1]["returncode"] = str(proc.returncode)
        rows.append(read_result_row(run_dir, variant, str(proc.returncode), cmd))

    add_baseline_deltas(rows, args)
    write_tsv(outdir / "summary.tsv", rows, SUMMARY_FIELDS)
    write_tsv(outdir / "commands.tsv", command_rows, COMMAND_FIELDS)
    print(outdir / "summary.tsv")
    return 1 if any(row.get("status") == "failed" for row in rows) else 0


class TrimVariant:
    def __init__(
        self,
        label: str,
        weak_kmers: bool,
        scan_kmers: int = 0,
        min_run: int = 0,
        count_slack: int = 0,
        max_bases: int = 0,
        terminal_trim_preset: str = "",
    ) -> None:
        self.label = label
        self.weak_kmers = weak_kmers
        self.scan_kmers = scan_kmers
        self.min_run = min_run
        self.count_slack = count_slack
        self.max_bases = max_bases
        self.terminal_trim_preset = terminal_trim_preset


def parse_csv_ints(value: str) -> list[int]:
    parsed = [int(item.strip()) for item in value.split(",") if item.strip()]
    if not parsed:
        raise SystemExit("integer list must contain at least one value")
    if any(item < 0 for item in parsed):
        raise SystemExit("integer list entries must be nonnegative")
    return list(dict.fromkeys(parsed))


def trim_variants(
    scan_kmers: list[int],
    min_runs: list[int],
    count_slacks: list[int],
    max_bases: list[int],
    include_baseline: bool = True,
    include_presets: list[str] | None = None,
) -> list[TrimVariant]:
    variants: list[TrimVariant] = []
    if include_baseline:
        variants.append(TrimVariant("baseline", False))
    seen = {variant.label for variant in variants}
    for preset in include_presets or []:
        config = TERMINAL_TRIM_PRESETS[preset]
        label = f"preset_{preset}"
        if label in seen:
            continue
        seen.add(label)
        variants.append(
            TrimVariant(
                label,
                bool(config["weak_kmers"]),
                int(config["scan_kmers"]),
                int(config["min_run"]),
                int(config["count_slack"]),
                int(config["max_bases"]),
                terminal_trim_preset=preset,
            )
        )
    for scan, run, slack, max_base in itertools.product(
        scan_kmers, min_runs, count_slacks, max_bases
    ):
        if scan == 0 or run == 0:
            continue
        label = f"trim_s{scan}_r{run}_c{slack}_b{max_base}"
        if label in seen:
            continue
        seen.add(label)
        variants.append(TrimVariant(label, True, scan, run, slack, max_base))
    if not variants:
        raise SystemExit("no terminal-trim variants were generated")
    return variants


def build_compare_cmd(
    args: argparse.Namespace,
    variant: TrimVariant,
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
        "mintx",
        "--threads",
        str(args.threads),
        "--k",
        str(args.k),
        "--min-count",
        str(args.min_count),
        "--min-len",
        str(args.min_len),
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
        "--mintx-component-paths",
        "--mintx-component-preset",
        args.component_preset,
    ]
    if args.right:
        cmd.extend(["--right", args.right])
    if args.truth:
        cmd.extend(["--truth", args.truth])
    if args.eval_k:
        cmd.extend(["--eval-k", str(args.eval_k)])
    if args.read_remap:
        cmd.append("--read-remap")
    if args.per_transcript_details:
        cmd.append("--per-transcript-details")
    if args.revcomp_left:
        cmd.append("--mintx-revcomp-left")
    if args.revcomp_right:
        cmd.append("--mintx-revcomp-right")
    if variant.terminal_trim_preset:
        cmd.extend(
            [
                "--mintx-component-terminal-trim-preset",
                variant.terminal_trim_preset,
            ]
        )
    elif variant.weak_kmers:
        cmd.extend(
            [
                "--mintx-component-terminal-trim-weak-kmers",
                "--mintx-component-terminal-trim-scan-kmers",
                str(variant.scan_kmers),
                "--mintx-component-terminal-trim-min-run",
                str(variant.min_run),
                "--mintx-component-terminal-trim-count-slack",
                str(variant.count_slack),
                "--mintx-component-terminal-trim-max-bases",
                str(variant.max_bases),
            ]
        )
    if args.extra_compare_args:
        cmd.extend(shlex.split(args.extra_compare_args))
    return cmd


def variant_row(variant: TrimVariant) -> dict[str, str]:
    return {
        "variant": variant.label,
        "terminal_trim_preset": variant.terminal_trim_preset,
        "terminal_trim_weak_kmers": str(variant.weak_kmers).lower(),
        "scan_kmers": str(variant.scan_kmers) if variant.weak_kmers else "",
        "min_run": str(variant.min_run) if variant.weak_kmers else "",
        "count_slack": str(variant.count_slack) if variant.weak_kmers else "",
        "max_bases": str(variant.max_bases) if variant.weak_kmers else "",
    }


def read_result_row(
    run_dir: Path,
    variant: TrimVariant,
    returncode: str,
    cmd: list[str],
) -> dict[str, str]:
    row = variant_row(variant)
    row.update(
        {
            "returncode": returncode,
            "summary_path": str(run_dir / "summary.tsv"),
            "command": " ".join(cmd),
        }
    )
    summary_path = run_dir / "summary.tsv"
    if not summary_path.exists():
        row["status"] = "failed"
        return row
    summary = read_tool_row(summary_path, "mintx")
    if summary is None:
        row["status"] = "failed"
        return row
    row.update({key: value for key, value in summary.items() if value is not None})
    if returncode not in ("0", "reused") and row.get("status") == "ok":
        row["status"] = "failed"
    return row


def read_tool_row(path: Path, tool: str) -> dict[str, str] | None:
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("tool") == tool:
                return row
    return None


def add_baseline_deltas(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    baseline = next((row for row in rows if row.get("variant") == "baseline"), None)
    if baseline is None and rows:
        baseline = rows[0]
    if baseline is None:
        return
    for row in rows:
        for metric in DELTA_METRICS:
            add_delta(row, baseline, metric, f"{metric}_delta")
        for metric, output in RATIO_METRICS:
            add_ratio(row, baseline, metric, output)
        row["quality_pass"] = quality_pass(row, args)
        row["resource_pass"] = resource_pass(row, args)


def add_delta(
    row: dict[str, str],
    baseline: dict[str, str],
    metric: str,
    output: str,
) -> None:
    current = parse_float(row.get(metric))
    base = parse_float(baseline.get(metric))
    if current is None or base is None:
        return
    row[output] = format_number(current - base)


def add_ratio(
    row: dict[str, str],
    baseline: dict[str, str],
    metric: str,
    output: str,
) -> None:
    current = parse_float(row.get(metric))
    base = parse_float(baseline.get(metric))
    if current is None or base in (None, 0.0):
        return
    row[output] = format_number(current / base)


def quality_pass(row: dict[str, str], args: argparse.Namespace) -> str:
    checks = [
        delta_at_least(
            row,
            "eval_path_full_recall_delta",
            -args.max_full_recall_loss,
        ),
        delta_at_least(
            row,
            "eval_full_interval_or_truth_contained_recall_delta",
            -args.max_full_recall_loss,
        ),
        delta_at_least(row, "eval_kmer_precision_delta", -args.max_kmer_precision_loss),
        delta_at_most(row, "eval_uncontained_contigs_delta", args.max_uncontained_increase),
        delta_at_most(row, "eval_path_chimeric_rate_delta", args.max_chimeric_rate_increase),
    ]
    observed = [check for check in checks if check is not None]
    if not observed:
        return ""
    return str(all(observed)).lower()


def resource_pass(row: dict[str, str], args: argparse.Namespace) -> str:
    checks = [
        ratio_at_most(row, "seconds_vs_baseline", args.max_seconds_ratio),
        ratio_at_most(row, "rss_vs_baseline", args.max_rss_ratio),
    ]
    observed = [check for check in checks if check is not None]
    if not observed:
        return ""
    return str(all(observed)).lower()


def delta_at_least(row: dict[str, str], field: str, threshold: float) -> bool | None:
    value = parse_float(row.get(field))
    return None if value is None else value >= threshold


def delta_at_most(row: dict[str, str], field: str, threshold: float) -> bool | None:
    value = parse_float(row.get(field))
    return None if value is None else value <= threshold


def ratio_at_most(row: dict[str, str], field: str, threshold: float) -> bool | None:
    value = parse_float(row.get(field))
    return None if value is None else value <= threshold


def parse_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    if parsed != parsed or parsed in (float("inf"), float("-inf")):
        return None
    return parsed


def format_number(value: float) -> str:
    return f"{value:.12g}"


def write_tsv(path: Path, rows: list[dict[str, str]], preferred: list[str]) -> None:
    fields = list(preferred)
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
