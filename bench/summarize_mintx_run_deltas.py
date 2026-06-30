#!/usr/bin/env python3
"""Summarize metric deltas between paired MinTx run directories."""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path


DEFAULT_EVAL_METRICS = [
    "full_transcript_recall",
    "mean_transcript_coverage",
    "full_transcript_kmer_recall",
    "mean_transcript_kmer_coverage",
    "kmer_recall",
    "kmer_precision",
    "uncontained_contigs",
    "path_chimeric_records",
    "record_inflation",
    "assembly_records",
    "assembly_bases",
]

DEFAULT_REPORT_METRICS = [
    "component_prune_exact_delete_preset",
    "component_path_exact_delete_prune_min_deleted_bases",
    "component_path_exact_delete_prune_max_source_targets",
    "component_path_exact_delete_prune_max_abundance_fraction_ratio",
    "component_path_exact_delete_prune_max_target_unique_kmers",
    "component_path_exact_delete_prune_soft_normal_only",
    "component_path_exact_delete_pruned_paths",
    "component_path_exact_delete_prune_tier_protected_paths",
    "component_path_exact_delete_prune_unique_kmer_protected_paths",
]

FIELDNAMES = [
    "row_type",
    "seed",
    "source",
    "metric",
    "status",
    "base",
    "new",
    "delta",
    "ratio",
    "base_path",
    "new_path",
    "note",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-pattern", required=True, help="baseline root pattern; may contain {seed}")
    parser.add_argument("--new-pattern", required=True, help="candidate root pattern; may contain {seed}")
    parser.add_argument("--seeds", default="", help="comma-separated seed list")
    parser.add_argument("--seed", action="append", default=[], help="seed to compare; may be repeated")
    parser.add_argument("--variant", default="memory", help="run subdirectory; use '.' for root")
    parser.add_argument("--eval-name", default="mintx.eval.tsv")
    parser.add_argument("--report-name", default="mintx.report.tsv")
    parser.add_argument(
        "--eval-metric",
        action="append",
        default=[],
        help="evaluation metric to summarize; defaults to preferred quality metrics",
    )
    parser.add_argument(
        "--report-metric",
        action="append",
        default=[],
        help="report metric to summarize; defaults to exact-prune report metrics",
    )
    parser.add_argument(
        "--require-eval-nonnegative",
        action="append",
        default=[],
        help="fail if candidate-baseline delta is below -tolerance for this eval metric",
    )
    parser.add_argument(
        "--require-eval-nonincreasing",
        action="append",
        default=[],
        help="fail if candidate-baseline delta is above tolerance for this eval metric",
    )
    parser.add_argument(
        "--require-new-report",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="fail unless each candidate report has exactly this value; may be repeated",
    )
    parser.add_argument("--tolerance", type=float, default=1e-12)
    parser.add_argument("--out", "-o", type=Path, help="write TSV here; stdout when omitted")
    args = parser.parse_args()

    seeds = parse_seed_args(args.seeds, args.seed)
    if not seeds:
        raise SystemExit("at least one seed is required via --seeds or --seed")
    eval_metrics = args.eval_metric or DEFAULT_EVAL_METRICS
    report_metrics = args.report_metric or DEFAULT_REPORT_METRICS
    required_new_report = parse_key_values(args.require_new_report)
    rows, failed = summarize_runs(
        args,
        seeds,
        eval_metrics,
        report_metrics,
        required_new_report,
    )
    write_tsv(args.out, rows)
    return 1 if failed else 0


def parse_seed_args(csv_seeds: str, repeated: list[str]) -> list[str]:
    seeds: list[str] = []
    for token in csv_seeds.split(","):
        seed = token.strip()
        if seed:
            seeds.append(seed)
    for seed in repeated:
        clean = seed.strip()
        if clean:
            seeds.append(clean)
    return seeds


def parse_key_values(items: list[str]) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise SystemExit(f"expected KEY=VALUE for --require-new-report, got {item!r}")
        key, value = item.split("=", 1)
        if not key:
            raise SystemExit(f"empty key in --require-new-report {item!r}")
        parsed[key] = value
    return parsed


def summarize_runs(
    args: argparse.Namespace,
    seeds: list[str],
    eval_metrics: list[str],
    report_metrics: list[str],
    required_new_report: dict[str, str],
) -> tuple[list[dict[str, str]], bool]:
    rows: list[dict[str, str]] = []
    numeric_values: dict[tuple[str, str], dict[str, list[float]]] = {}
    failed = False
    for seed in seeds:
        base_root = run_output_dir(expand_pattern(args.base_pattern, seed), args.variant)
        new_root = run_output_dir(expand_pattern(args.new_pattern, seed), args.variant)
        base_eval = read_metric_tsv(base_root / args.eval_name)
        new_eval = read_metric_tsv(new_root / args.eval_name)
        base_report = read_metric_tsv(base_root / args.report_name)
        new_report = read_metric_tsv(new_root / args.report_name)

        for metric in eval_metrics:
            row, values = metric_row(
                "seed_metric",
                seed,
                "eval",
                metric,
                base_eval,
                new_eval,
                base_root / args.eval_name,
                new_root / args.eval_name,
            )
            failed = failed or eval_gate_failed(metric, values, args)
            rows.append(row)
            add_numeric_values(numeric_values, "eval", metric, values)

        for metric in report_metrics:
            row, values = metric_row(
                "seed_metric",
                seed,
                "report",
                metric,
                base_report,
                new_report,
                base_root / args.report_name,
                new_root / args.report_name,
            )
            rows.append(row)
            add_numeric_values(numeric_values, "report", metric, values)

        for key, expected in required_new_report.items():
            actual = new_report.get(key, "")
            status = "ok" if actual == expected else "failed"
            failed = failed or status != "ok"
            rows.append(
                make_row(
                    "new_report_requirement",
                    seed,
                    "report",
                    key,
                    status,
                    new=actual,
                    new_path=new_root / args.report_name,
                    note=f"expected={expected}",
                )
            )

    for (source, metric), values in sorted(numeric_values.items()):
        rows.append(aggregate_row("aggregate_mean", source, metric, values, len(seeds), mean))
        rows.append(aggregate_row("aggregate_sum", source, metric, values, len(seeds), sum_values))

    return rows, failed


def expand_pattern(pattern: str, seed: str) -> Path:
    try:
        return Path(pattern.format(seed=seed))
    except KeyError as exc:
        raise SystemExit(f"unknown format key in pattern: {exc}") from exc


def run_output_dir(root: Path, variant: str) -> Path:
    if variant in {"", "."}:
        return root
    return root / variant


def read_metric_tsv(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return {}
        key_field = reader.fieldnames[0]
        value_field = reader.fieldnames[1] if len(reader.fieldnames) > 1 else ""
        result: dict[str, str] = {}
        for row in reader:
            key = row.get("metric") or row.get(key_field) or ""
            value = row.get("value") or (row.get(value_field) if value_field else "") or ""
            if key:
                result[key] = value
        return result


def metric_row(
    row_type: str,
    seed: str,
    source: str,
    metric: str,
    base_values: dict[str, str],
    new_values: dict[str, str],
    base_path: Path,
    new_path: Path,
) -> tuple[dict[str, str], tuple[float | None, float | None]]:
    base = base_values.get(metric, "")
    new = new_values.get(metric, "")
    base_float = parse_float(base)
    new_float = parse_float(new)
    if base == "" or new == "":
        status = "missing"
        values = (base_float, new_float)
        delta = ""
        ratio = ""
    elif base_float is not None and new_float is not None:
        status = "ok"
        values = (base_float, new_float)
        delta = format_number(new_float - base_float)
        ratio = format_number(new_float / base_float if base_float else math.nan)
    else:
        status = "same" if base == new else "different"
        values = (base_float, new_float)
        delta = ""
        ratio = ""
    return (
        make_row(
            row_type,
            seed,
            source,
            metric,
            status,
            base=base,
            new=new,
            delta=delta,
            ratio=ratio,
            base_path=base_path,
            new_path=new_path,
        ),
        values,
    )


def eval_gate_failed(
    metric: str,
    values: tuple[float | None, float | None],
    args: argparse.Namespace,
) -> bool:
    base, new = values
    if base is None or new is None:
        return metric in set(args.require_eval_nonnegative + args.require_eval_nonincreasing)
    delta = new - base
    if metric in args.require_eval_nonnegative and delta < -args.tolerance:
        return True
    if metric in args.require_eval_nonincreasing and delta > args.tolerance:
        return True
    return False


def add_numeric_values(
    numeric_values: dict[tuple[str, str], dict[str, list[float]]],
    source: str,
    metric: str,
    values: tuple[float | None, float | None],
) -> None:
    base, new = values
    if base is None and new is None:
        return
    item = numeric_values.setdefault((source, metric), {"base": [], "new": []})
    if base is not None:
        item["base"].append(base)
    if new is not None:
        item["new"].append(new)


def aggregate_row(
    row_type: str,
    source: str,
    metric: str,
    values: dict[str, list[float]],
    expected: int,
    reducer,
) -> dict[str, str]:
    base_values = values["base"]
    new_values = values["new"]
    base = reducer(base_values)
    new = reducer(new_values)
    return make_row(
        row_type,
        "",
        source,
        metric,
        "ok" if len(base_values) == expected and len(new_values) == expected else "partial",
        base=format_number(base),
        new=format_number(new),
        delta=format_number(new - base),
        ratio=format_number(new / base if base else math.nan),
        note=f"base_seen={len(base_values)};new_seen={len(new_values)};expected={expected}",
    )


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else math.nan


def sum_values(values: list[float]) -> float:
    return sum(values)


def parse_float(value: str) -> float | None:
    if value == "":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if not math.isfinite(parsed):
        return None
    return parsed


def format_number(value: float) -> str:
    value = float(value)
    if not math.isfinite(value):
        return ""
    if value.is_integer():
        return str(int(value))
    return f"{value:.12g}"


def make_row(
    row_type: str,
    seed: str,
    source: str,
    metric: str,
    status: str,
    *,
    base: str = "",
    new: str = "",
    delta: str = "",
    ratio: str = "",
    base_path: Path | str = "",
    new_path: Path | str = "",
    note: str = "",
) -> dict[str, str]:
    return {
        "row_type": row_type,
        "seed": seed,
        "source": source,
        "metric": metric,
        "status": status,
        "base": base,
        "new": new,
        "delta": delta,
        "ratio": ratio,
        "base_path": str(base_path),
        "new_path": str(new_path),
        "note": note,
    }


def write_tsv(path: Path | None, rows: list[dict[str, str]]) -> None:
    if path is None:
        writer = csv.DictWriter(sys.stdout, delimiter="\t", fieldnames=FIELDNAMES, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)
    print(path)


if __name__ == "__main__":
    raise SystemExit(main())
