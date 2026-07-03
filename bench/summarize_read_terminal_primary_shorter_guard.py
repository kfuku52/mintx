#!/usr/bin/env python3
"""Aggregate primary-shorter read-terminal replay probes into a promotion guard."""

from __future__ import annotations

import argparse
import csv
import math
import shlex
from pathlib import Path


FIELDS = [
    "variant",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "runs",
    "run_dirs",
    "surface_profiles",
    "compare_variant",
    "compare_variant_arg",
    "compare_arg",
    "required_report_sum",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "candidate_rows_sum",
    "eligible_rows_sum",
    "selected_rows_sum",
    "selected_added_bases_sum",
    "primary_shorter_rows_sum",
    "trimmed_minus_added_bases_sum",
    "source_bridge_support_sum_min",
    "source_bridge_support_sum_median",
    "source_min_bridge_support_min",
    "source_mean_cov_min",
    "trimmed_extension_bases_max",
    "component_introduced_novel_kmers_max",
    "kmer_precision_min",
    "uncontained_contigs_max",
    "uncontained_novel_kmer_contigs_max",
    "changed_transcripts_sum",
    "interval_improved_transcripts_sum",
    "interval_worsened_transcripts_sum",
    "kmer_improved_transcripts_sum",
    "kmer_worsened_transcripts_sum",
    "terminal_gap_improved_transcripts_sum",
    "terminal_gap_worsened_transcripts_sum",
    "target_interval_improved_transcripts_sum",
    "target_interval_worsened_transcripts_sum",
    "target_terminal_gap_improved_transcripts_sum",
    "target_terminal_gap_worsened_transcripts_sum",
    "full_interval_delta_sum",
    "interval_75_delta_sum",
    "interval_50_delta_sum",
    "terminal_gap_delta_sum",
    "completion_uncovered_bases_delta_sum",
    "target_uncovered_delta_sum",
]


SUMMARY_CANDIDATES = ["replay.summary.tsv", "replay_summary.tsv"]
SELECTED_CANDIDATES = ["replay.selected.tsv", "replay_selected.tsv"]
EVAL_CANDIDATES = ["replay.eval.tsv", "replay_eval.tsv"]
DELTA_CANDIDATES = ["replay.delta_summary.tsv", "replay_delta_summary.tsv"]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--variant",
        action="append",
        required=True,
        help="variant run directory, or LABEL=DIR. Repeated labels aggregate runs.",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional TSV containing only recommended=true rows",
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help="optional TSV containing recommended rows with compare_arg fields",
    )
    parser.add_argument("--min-runs", type=int, default=1)
    parser.add_argument("--min-selected-rows", type=int, default=1)
    parser.add_argument("--min-selected-added-bases", type=int, default=1)
    parser.add_argument("--min-primary-shorter-rows", type=int, default=1)
    parser.add_argument("--min-selected-source-bridge-support-sum", type=float, default=0.0)
    parser.add_argument("--min-kmer-precision", type=float, default=1.0)
    parser.add_argument("--max-uncontained-contigs", type=float, default=0.0)
    parser.add_argument("--max-uncontained-novel-kmer-contigs", type=float, default=0.0)
    parser.add_argument("--min-interval-improved-transcripts", type=int, default=1)
    parser.add_argument("--max-interval-worsened-transcripts", type=int, default=0)
    parser.add_argument("--min-kmer-improved-transcripts", type=int, default=1)
    parser.add_argument("--max-kmer-worsened-transcripts", type=int, default=0)
    parser.add_argument("--min-terminal-gap-improved-transcripts", type=int, default=1)
    parser.add_argument("--max-terminal-gap-worsened-transcripts", type=int, default=0)
    parser.add_argument("--min-full-interval-delta", type=float, default=0.0)
    parser.add_argument("--min-interval-50-delta", type=float, default=0.0)
    parser.add_argument("--max-completion-uncovered-bases-delta", type=float, default=0.0)
    args = parser.parse_args()

    grouped: dict[str, list[Path]] = {}
    for spec in args.variant:
        label, path = parse_variant_spec(spec)
        grouped.setdefault(label, []).append(path)

    rows = [build_group_row(label, paths, args) for label, paths in sorted(grouped.items())]
    rank_rows(rows)
    rows.sort(key=output_sort_key)
    write_tsv(args.out, rows, FIELDS)
    recommended_rows = [row for row in rows if row["recommended"] == "true"]
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommended_rows, FIELDS)
    if args.variant_plan_out:
        write_tsv(args.variant_plan_out, recommended_rows, FIELDS)
    return 0


def parse_variant_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw = spec.split("=", 1)
        if label and raw:
            return label, Path(raw)
    path = Path(spec)
    return path.name, path


def build_group_row(label: str, paths: list[Path], args: argparse.Namespace) -> dict[str, str]:
    runs = [read_run(path) for path in paths]
    selected_rows = [row for run in runs for row in run["selected"]]
    surface_profiles = sorted(
        {
            run["summary"].get("surface_profile", "")
            for run in runs
            if run["summary"].get("surface_profile", "")
        }
    )
    source_bridge_values = numeric_values(selected_rows, "source_bridge_support_sum")
    source_min_bridge_values = numeric_values(selected_rows, "source_min_bridge_support")
    source_cov_values = numeric_values(selected_rows, "source_mean_cov")
    trimmed_extension_values = numeric_values(selected_rows, "trimmed_extension_bases")
    component_novel_values = numeric_values(
        selected_rows,
        "component_introduced_novel_kmers",
    )
    compare_arg = build_compare_arg(surface_profiles, runs)
    compare_variant = build_compare_variant(label, surface_profiles)
    row = {
        "variant": label,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "",
        "recommendation_reason": "",
        "recommendation_score": "",
        "runs": str(len(runs)),
        "run_dirs": ";".join(str(run["path"]) for run in runs),
        "surface_profiles": ",".join(surface_profiles),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "compare_arg": compare_arg,
        "required_report_sum": (
            "read_terminal_support_rejected_replay_selected_rows>=1;"
            "read_terminal_support_rejected_replay_added_bases>=1"
        ),
        "candidate_delta_gate": default_delta_gate(),
        "required_summary_sum_delta": default_delta_gate(),
        "candidate_rows_sum": format_int(sum_run_int(runs, "summary", "candidate_rows")),
        "eligible_rows_sum": format_int(sum_run_int(runs, "summary", "eligible_rows")),
        "selected_rows_sum": format_int(sum_run_int(runs, "summary", "selected_rows")),
        "selected_added_bases_sum": format_int(sum_run_int(runs, "summary", "added_bases")),
        "primary_shorter_rows_sum": format_int(
            sum_run_int(runs, "summary", "selected_shorter_sequence_added_bases_rows")
        ),
        "trimmed_minus_added_bases_sum": format_int(
            sum_run_int(runs, "summary", "selected_trimmed_minus_added_bases_sum")
        ),
        "source_bridge_support_sum_min": format_optional_float(min_optional(source_bridge_values)),
        "source_bridge_support_sum_median": format_optional_float(
            median_optional(source_bridge_values)
        ),
        "source_min_bridge_support_min": format_optional_float(
            min_optional(source_min_bridge_values)
        ),
        "source_mean_cov_min": format_optional_float(min_optional(source_cov_values)),
        "trimmed_extension_bases_max": format_optional_float(
            max_optional(trimmed_extension_values)
        ),
        "component_introduced_novel_kmers_max": format_optional_float(
            max_optional(component_novel_values)
        ),
        "kmer_precision_min": format_optional_float(
            min_optional(run_metric_values(runs, "kmer_precision"))
        ),
        "uncontained_contigs_max": format_optional_float(
            max_optional(run_metric_values(runs, "uncontained_contigs"))
        ),
        "uncontained_novel_kmer_contigs_max": format_optional_float(
            max_optional(run_metric_values(runs, "uncontained_novel_kmer_contigs"))
        ),
        "changed_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "changed_transcripts")
        ),
        "interval_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "interval_improved_transcripts")
        ),
        "interval_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "interval_worsened_transcripts")
        ),
        "kmer_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "kmer_improved_transcripts")
        ),
        "kmer_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "kmer_worsened_transcripts")
        ),
        "terminal_gap_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "terminal_gap_improved_transcripts")
        ),
        "terminal_gap_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "terminal_gap_worsened_transcripts")
        ),
        "target_interval_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_interval_improved_transcripts")
        ),
        "target_interval_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_interval_worsened_transcripts")
        ),
        "target_terminal_gap_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_terminal_gap_improved_transcripts")
        ),
        "target_terminal_gap_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_terminal_gap_worsened_transcripts")
        ),
        "full_interval_delta_sum": format_float(
            sum_run_float(runs, "delta", "full_interval_delta")
        ),
        "interval_75_delta_sum": format_float(
            sum_run_float(runs, "delta", "interval_75_delta")
        ),
        "interval_50_delta_sum": format_float(
            sum_run_float(runs, "delta", "interval_50_delta")
        ),
        "terminal_gap_delta_sum": format_float(
            sum_run_float(runs, "delta", "terminal_gap_delta_sum")
        ),
        "completion_uncovered_bases_delta_sum": format_float(
            sum_run_float(runs, "delta", "completion_uncovered_bases_delta")
        ),
        "target_uncovered_delta_sum": format_float(
            sum_run_float(runs, "delta", "target_uncovered_delta_sum")
        ),
    }
    row["recommendation_status"], row["recommendation_reason"] = recommendation_state(
        row,
        args,
    )
    row["recommendation_score"] = format_float(recommendation_score(row))
    return row


def read_run(path: Path) -> dict[str, object]:
    summary_path = find_existing(path, SUMMARY_CANDIDATES)
    selected_path = find_existing(path, SELECTED_CANDIDATES)
    eval_path = find_existing(path, EVAL_CANDIDATES)
    delta_path = find_existing(path, DELTA_CANDIDATES)
    return {
        "path": path,
        "summary": first_row(summary_path),
        "selected": read_tsv(selected_path),
        "eval": read_metric_tsv(eval_path),
        "delta": first_row(delta_path),
    }


def find_existing(path: Path, names: list[str]) -> Path:
    for name in names:
        candidate = path / name
        if candidate.exists():
            return candidate
    raise FileNotFoundError(f"{path} does not contain any of: {', '.join(names)}")


def rank_rows(rows: list[dict[str, str]]) -> None:
    passing = [row for row in rows if row["recommendation_status"] == "passing_candidate"]
    passing.sort(key=rank_sort_key)
    for rank, row in enumerate(passing, start=1):
        row["recommendation_rank"] = str(rank)
        if rank == 1:
            row["recommended"] = "true"
            row["recommendation_status"] = "recommended"
            row["recommendation_reason"] = "rank_1_primary_shorter_guard"


def recommendation_state(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, str]:
    reasons: list[str] = []
    add_min_int_reason(reasons, row, "runs", args.min_runs, "runs_below_min")
    add_min_int_reason(
        reasons,
        row,
        "selected_rows_sum",
        args.min_selected_rows,
        "selected_rows_below_min",
    )
    add_min_int_reason(
        reasons,
        row,
        "selected_added_bases_sum",
        args.min_selected_added_bases,
        "selected_added_bases_below_min",
    )
    add_min_int_reason(
        reasons,
        row,
        "primary_shorter_rows_sum",
        args.min_primary_shorter_rows,
        "primary_shorter_rows_below_min",
    )
    add_min_float_reason(
        reasons,
        row,
        "source_bridge_support_sum_min",
        args.min_selected_source_bridge_support_sum,
        "selected_source_bridge_support_sum_below_min",
        require_value=parse_int(row.get("selected_rows_sum")) > 0,
    )
    add_min_float_reason(
        reasons,
        row,
        "kmer_precision_min",
        args.min_kmer_precision,
        "kmer_precision_below_min",
    )
    add_max_float_reason(
        reasons,
        row,
        "uncontained_contigs_max",
        args.max_uncontained_contigs,
        "uncontained_contigs_above_max",
    )
    add_max_float_reason(
        reasons,
        row,
        "uncontained_novel_kmer_contigs_max",
        args.max_uncontained_novel_kmer_contigs,
        "uncontained_novel_kmer_contigs_above_max",
    )
    add_min_int_reason(
        reasons,
        row,
        "interval_improved_transcripts_sum",
        args.min_interval_improved_transcripts,
        "interval_improved_transcripts_below_min",
    )
    add_max_int_reason(
        reasons,
        row,
        "interval_worsened_transcripts_sum",
        args.max_interval_worsened_transcripts,
        "interval_worsened_transcripts_above_max",
    )
    add_min_int_reason(
        reasons,
        row,
        "kmer_improved_transcripts_sum",
        args.min_kmer_improved_transcripts,
        "kmer_improved_transcripts_below_min",
    )
    add_max_int_reason(
        reasons,
        row,
        "kmer_worsened_transcripts_sum",
        args.max_kmer_worsened_transcripts,
        "kmer_worsened_transcripts_above_max",
    )
    add_min_int_reason(
        reasons,
        row,
        "terminal_gap_improved_transcripts_sum",
        args.min_terminal_gap_improved_transcripts,
        "terminal_gap_improved_transcripts_below_min",
    )
    add_max_int_reason(
        reasons,
        row,
        "terminal_gap_worsened_transcripts_sum",
        args.max_terminal_gap_worsened_transcripts,
        "terminal_gap_worsened_transcripts_above_max",
    )
    add_min_float_reason(
        reasons,
        row,
        "full_interval_delta_sum",
        args.min_full_interval_delta,
        "full_interval_delta_below_min",
    )
    add_min_float_reason(
        reasons,
        row,
        "interval_50_delta_sum",
        args.min_interval_50_delta,
        "interval_50_delta_below_min",
    )
    add_max_float_reason(
        reasons,
        row,
        "completion_uncovered_bases_delta_sum",
        args.max_completion_uncovered_bases_delta,
        "completion_uncovered_bases_delta_above_max",
    )
    if reasons:
        return "rejected", ";".join(reasons)
    return "passing_candidate", "passes_primary_shorter_guard"


def add_min_int_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    minimum: int,
    reason: str,
) -> None:
    if parse_int(row.get(key)) < minimum:
        reasons.append(reason)


def add_max_int_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    maximum: int,
    reason: str,
) -> None:
    if parse_int(row.get(key)) > maximum:
        reasons.append(reason)


def add_min_float_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    minimum: float,
    reason: str,
    *,
    require_value: bool = True,
) -> None:
    raw = row.get(key, "")
    if not raw:
        if require_value and minimum > 0:
            reasons.append(reason)
        return
    if parse_float(raw) < minimum:
        reasons.append(reason)


def add_max_float_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    maximum: float,
    reason: str,
) -> None:
    raw = row.get(key, "")
    if raw and parse_float(raw) > maximum:
        reasons.append(reason)


def build_compare_arg(surface_profiles: list[str], runs: list[dict[str, object]]) -> str:
    if len(surface_profiles) != 1:
        return ""
    profile = surface_profiles[0]
    parts = [
        "--mintx-component-read-terminal-support-rejected-replay",
        "auto",
        "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
        "--mintx-component-read-terminal-support-rejected-replay-surface-profile",
        profile,
    ]
    if profile not in {"open_terminal_max5", "open_terminal_bridge12_max30"}:
        append_common_value_arg(
            parts,
            runs,
            "min_source_bridge_support_sum",
            "--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum",
        )
        append_common_value_arg(
            parts,
            runs,
            "max_trimmed_extension_bases",
            "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
        )
        if common_summary_value(runs, "allow_primary_shorter_sequence_added_bases") == "true":
            parts.append(
                "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases"
            )
    return shlex.join(parts)


def append_common_value_arg(
    parts: list[str],
    runs: list[dict[str, object]],
    summary_key: str,
    compare_arg: str,
) -> None:
    value = common_summary_value(runs, summary_key)
    if value and value != "0":
        parts.extend([compare_arg, value])


def common_summary_value(runs: list[dict[str, object]], key: str) -> str:
    values = {run_section(run, "summary").get(key, "") for run in runs}
    values.discard("")
    if len(values) == 1:
        return next(iter(values))
    return ""


def build_compare_variant(label: str, surface_profiles: list[str]) -> str:
    parts = ["rtsr", "primary_shorter", safe_label(label)]
    if len(surface_profiles) == 1:
        parts.extend(["profile", safe_label(surface_profiles[0])])
    return "_".join(part for part in parts if part)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return f"--compare-variant {shlex.quote(compare_variant)} {shlex.quote(compare_arg)}"


def default_delta_gate() -> str:
    return ";".join(
        [
            "read_terminal_support_rejected_replay_delta_kmer_improved_transcripts>=1",
            "read_terminal_support_rejected_replay_delta_kmer_worsened_transcripts<=0",
            "read_terminal_support_rejected_replay_delta_interval_worsened_transcripts<=0",
            "read_terminal_support_rejected_replay_delta_terminal_gap_worsened_transcripts<=0",
            "read_terminal_support_rejected_replay_delta_interval_50_delta>=0",
            "read_terminal_support_rejected_replay_delta_full_interval_delta>=0",
        ]
    )


def recommendation_score(row: dict[str, str]) -> float:
    return (
        parse_float(row.get("selected_added_bases_sum"))
        + parse_float(row.get("primary_shorter_rows_sum")) * 25.0
        + parse_float(row.get("interval_improved_transcripts_sum")) * 10.0
        + parse_float(row.get("kmer_improved_transcripts_sum"))
        + max(0.0, -parse_float(row.get("terminal_gap_delta_sum"))) * 0.01
    )


def rank_sort_key(row: dict[str, str]) -> tuple[float, float, float, float, str]:
    return (
        -recommendation_score(row),
        -parse_float(row.get("primary_shorter_rows_sum")),
        -parse_float(row.get("selected_added_bases_sum")),
        parse_float(row.get("terminal_gap_delta_sum")),
        row.get("variant", ""),
    )


def output_sort_key(row: dict[str, str]) -> tuple[int, str, str]:
    return (
        0 if row.get("recommended") == "true" else 1,
        row.get("recommendation_rank", "") or "999999",
        row.get("variant", ""),
    )


def sum_run_int(runs: list[dict[str, object]], section: str, key: str) -> int:
    return sum(parse_int(run_section(run, section).get(key)) for run in runs)


def sum_run_float(runs: list[dict[str, object]], section: str, key: str) -> float:
    return sum(parse_float(run_section(run, section).get(key)) for run in runs)


def run_metric_values(runs: list[dict[str, object]], key: str) -> list[float]:
    return [parse_float(run_section(run, "eval").get(key)) for run in runs]


def run_section(run: dict[str, object], section: str) -> dict[str, str]:
    value = run[section]
    assert isinstance(value, dict)
    return value


def numeric_values(rows: list[dict[str, str]], key: str) -> list[float]:
    values: list[float] = []
    for row in rows:
        raw = str(row.get(key, "")).strip()
        if raw:
            values.append(parse_float(raw))
    return values


def min_optional(values: list[float]) -> float | None:
    return min(values) if values else None


def max_optional(values: list[float]) -> float | None:
    return max(values) if values else None


def median_optional(values: list[float]) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[middle]
    return (ordered[middle - 1] + ordered[middle]) / 2.0


def read_metric_tsv(path: Path) -> dict[str, str]:
    metrics: dict[str, str] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metric = row.get("metric", "")
            if metric:
                metrics[metric] = row.get("value", "")
    return metrics


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def first_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"), {})


def parse_float(text: str | None) -> float:
    raw = str(text or "").strip()
    if not raw:
        return 0.0
    value = float(raw)
    if math.isnan(value):
        return 0.0
    return value


def parse_int(text: str | None) -> int:
    return int(parse_float(text))


def format_int(value: int | float) -> str:
    return str(int(value))


def format_float(value: float) -> str:
    if abs(value - round(value)) < 1e-12:
        return str(int(round(value)))
    return f"{value:.12g}"


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return format_float(value)


def safe_label(text: str) -> str:
    out = []
    for char in text.lower():
        out.append(char if char.isalnum() else "_")
    return "_".join(part for part in "".join(out).split("_") if part)


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
