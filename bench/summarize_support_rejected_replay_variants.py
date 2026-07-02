#!/usr/bin/env python3
"""Summarize and rank support-rejected replay variant probes."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


FIELDS = [
    "variant",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "variant_dir",
    "replay_summary",
    "eval",
    "delta_summary",
    "selected_rows",
    "selected_added_bases",
    "kmer_precision",
    "uncontained_contigs",
    "uncontained_contigs_delta",
    "kmer_recall",
    "kmer_recall_delta",
    "mean_transcript_coverage",
    "mean_transcript_coverage_delta",
    "changed_transcripts",
    "interval_improved_transcripts",
    "kmer_improved_transcripts",
    "terminal_gap_improved_transcripts",
    "terminal_gap_delta_sum",
    "full_interval_delta",
    "interval_75_delta",
    "interval_50_delta",
    "replay_args",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "variants",
        nargs="+",
        help=(
            "variant directory, or LABEL=DIR. Each directory should contain "
            "replay_summary.tsv, replay.eval.tsv, and replay_delta_summary.tsv."
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional TSV containing recommended=true rows",
    )
    parser.add_argument(
        "--baseline-eval",
        type=Path,
        help="optional baseline evaluate_sim metric TSV used for eval deltas",
    )
    parser.add_argument(
        "--replay-arg",
        action="append",
        default=[],
        help="optional LABEL=ARG_STRING captured in replay_args",
    )
    parser.add_argument("--min-kmer-precision", type=float, default=1.0)
    parser.add_argument("--max-uncontained-delta", type=float, default=0.0)
    parser.add_argument("--min-selected-rows", type=int, default=1)
    parser.add_argument("--min-kmer-recall-delta", type=float, default=0.0)
    args = parser.parse_args()

    baseline_eval = read_metric_tsv(args.baseline_eval) if args.baseline_eval else {}
    replay_args = parse_label_values(args.replay_arg)
    rows = [
        build_row(label, path, baseline_eval, replay_args.get(label, ""), args)
        for label, path in map(parse_variant_spec, args.variants)
    ]
    rank_rows(rows)
    write_tsv(args.out, rows, FIELDS)
    if args.recommendation_out:
        write_tsv(
            args.recommendation_out,
            [row for row in rows if row["recommended"] == "true"],
            FIELDS,
        )
    return 0


def parse_variant_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw = spec.split("=", 1)
        if label and raw:
            return label, Path(raw)
    path = Path(spec)
    return path.name, path


def parse_label_values(values: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for value in values:
        if "=" not in value:
            continue
        label, raw = value.split("=", 1)
        if label:
            out[label] = raw
    return out


def build_row(
    label: str,
    path: Path,
    baseline_eval: dict[str, str],
    replay_args: str,
    args: argparse.Namespace,
) -> dict[str, str]:
    replay_summary_path = path / "replay_summary.tsv"
    eval_path = path / "replay.eval.tsv"
    delta_summary_path = path / "replay_delta_summary.tsv"
    replay = first_row(replay_summary_path)
    eval_metrics = read_metric_tsv(eval_path)
    delta = first_row(delta_summary_path)
    uncontained = metric_float(eval_metrics, "uncontained_contigs")
    baseline_uncontained = metric_float(baseline_eval, "uncontained_contigs")
    kmer_recall = metric_float(eval_metrics, "kmer_recall")
    baseline_kmer_recall = metric_float(baseline_eval, "kmer_recall")
    mean_cov = metric_float(eval_metrics, "mean_transcript_coverage")
    baseline_mean_cov = metric_float(baseline_eval, "mean_transcript_coverage")
    row = {
        "variant": label,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "",
        "recommendation_reason": "",
        "variant_dir": str(path),
        "replay_summary": str(replay_summary_path),
        "eval": str(eval_path),
        "delta_summary": str(delta_summary_path),
        "selected_rows": replay.get("selected_rows", "0"),
        "selected_added_bases": replay.get("added_bases", "0"),
        "kmer_precision": eval_metrics.get("kmer_precision", ""),
        "uncontained_contigs": eval_metrics.get("uncontained_contigs", ""),
        "uncontained_contigs_delta": format_float(uncontained - baseline_uncontained),
        "kmer_recall": eval_metrics.get("kmer_recall", ""),
        "kmer_recall_delta": format_float(kmer_recall - baseline_kmer_recall),
        "mean_transcript_coverage": eval_metrics.get("mean_transcript_coverage", ""),
        "mean_transcript_coverage_delta": format_float(mean_cov - baseline_mean_cov),
        "changed_transcripts": delta.get("changed_transcripts", "0"),
        "interval_improved_transcripts": delta.get("interval_improved_transcripts", "0"),
        "kmer_improved_transcripts": delta.get("kmer_improved_transcripts", "0"),
        "terminal_gap_improved_transcripts": delta.get(
            "terminal_gap_improved_transcripts", "0"
        ),
        "terminal_gap_delta_sum": delta.get("terminal_gap_delta_sum", "0"),
        "full_interval_delta": delta.get("full_interval_delta", "0"),
        "interval_75_delta": delta.get("interval_75_delta", "0"),
        "interval_50_delta": delta.get("interval_50_delta", "0"),
        "replay_args": replay_args,
    }
    row["recommendation_status"], row["recommendation_reason"] = recommendation_state(row, args)
    return row


def rank_rows(rows: list[dict[str, str]]) -> None:
    passing = [row for row in rows if row["recommendation_status"] == "passing"]
    passing.sort(key=recommendation_key)
    for idx, row in enumerate(passing, start=1):
        row["recommendation_rank"] = str(idx)
        if idx == 1:
            row["recommended"] = "true"
            row["recommendation_status"] = "recommended"


def recommendation_state(row: dict[str, str], args: argparse.Namespace) -> tuple[str, str]:
    if parse_float(row["kmer_precision"]) < args.min_kmer_precision:
        return "rejected", "kmer_precision_below_min"
    if parse_float(row["uncontained_contigs_delta"]) > args.max_uncontained_delta:
        return "rejected", "uncontained_delta_above_max"
    if parse_int(row["selected_rows"]) < args.min_selected_rows:
        return "rejected", "selected_rows_below_min"
    if parse_float(row["kmer_recall_delta"]) < args.min_kmer_recall_delta:
        return "rejected", "kmer_recall_delta_below_min"
    return "passing", "passes_safety_and_activity"


def recommendation_key(row: dict[str, str]) -> tuple[float, float, float, int, int, str]:
    return (
        -parse_float(row["kmer_recall_delta"]),
        -parse_float(row["mean_transcript_coverage_delta"]),
        parse_float(row["terminal_gap_delta_sum"]),
        -parse_int(row["interval_improved_transcripts"]),
        -parse_int(row["selected_added_bases"]),
        row["variant"],
    )


def read_metric_tsv(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    metrics: dict[str, str] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metric = row.get("metric", "")
            if metric:
                metrics[metric] = row.get("value", "")
    return metrics


def first_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"), {})


def metric_float(metrics: dict[str, str], key: str) -> float:
    return parse_float(metrics.get(key, "0"))


def parse_float(text: str | None) -> float:
    raw = str(text or "").strip()
    if not raw:
        return 0.0
    return float(raw)


def parse_int(text: str | None) -> int:
    return int(parse_float(text))


def format_float(value: float) -> str:
    return f"{value:.6f}"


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
        for row in rows:
            writer.writerow(row)


if __name__ == "__main__":
    raise SystemExit(main())
