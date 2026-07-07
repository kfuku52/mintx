#!/usr/bin/env python3
"""Summarize mate-union replay ablation variants from compare.py summaries."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


FIELDS = [
    "label",
    "tool",
    "status",
    "seconds",
    "peak_rss_mib",
    "base_full_plus",
    "replay_full_plus",
    "delta_full_plus",
    "base_partial_or_full",
    "replay_partial_or_full",
    "delta_partial_or_full",
    "base_mean_coverage",
    "replay_mean_coverage",
    "delta_mean_coverage",
    "base_kmer_precision",
    "replay_kmer_precision",
    "delta_kmer_precision",
    "base_uncontained",
    "replay_uncontained",
    "delta_uncontained",
    "base_path_chimeric_rate",
    "replay_path_chimeric_rate",
    "delta_path_chimeric_rate",
    "gate_status",
    "promoted",
    "appended_records",
    "input_assembly_stitched_records",
    "terminal_kmer_extend_records",
    "contained_output_pruned_records",
    "summary",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--variant",
        action="append",
        required=True,
        help="variant in LABEL=SUMMARY_TSV form",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--markdown-out", type=Path)
    args = parser.parse_args()

    rows = [summarize_variant(spec) for spec in args.variant]
    write_tsv(args.out, rows)
    if args.markdown_out:
        write_markdown(args.markdown_out, rows)
    print(args.out)
    if args.markdown_out:
        print(args.markdown_out)
    return 0


def summarize_variant(spec: str) -> dict[str, str]:
    if "=" not in spec:
        raise SystemExit(f"variant must be LABEL=SUMMARY_TSV: {spec}")
    label, raw_path = spec.split("=", 1)
    path = Path(raw_path)
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit(f"empty summary: {path}")
    row = rows[0]

    out = {
        "label": label,
        "tool": row.get("tool", ""),
        "status": row.get("status", ""),
        "seconds": row.get("seconds", ""),
        "peak_rss_mib": mib(row.get("peak_rss_bytes", "")),
        "base_full_plus": row.get("eval_full_interval_or_truth_contained_recall", ""),
        "replay_full_plus": row.get(
            "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall",
            "",
        ),
        "base_partial_or_full": row.get("eval_partial_or_full_transcript_recall", ""),
        "replay_partial_or_full": row.get(
            "read_terminal_mate_union_rescue_replay_eval_partial_or_full_transcript_recall",
            "",
        ),
        "base_mean_coverage": row.get("eval_mean_transcript_coverage", ""),
        "replay_mean_coverage": row.get(
            "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage",
            "",
        ),
        "base_kmer_precision": row.get("eval_kmer_precision", ""),
        "replay_kmer_precision": row.get(
            "read_terminal_mate_union_rescue_replay_eval_kmer_precision",
            "",
        ),
        "base_uncontained": row.get("eval_uncontained_contigs", ""),
        "replay_uncontained": row.get(
            "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs",
            "",
        ),
        "base_path_chimeric_rate": row.get("eval_path_chimeric_rate", ""),
        "replay_path_chimeric_rate": row.get(
            "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate",
            "",
        ),
        "gate_status": row.get(
            "read_terminal_mate_union_rescue_replay_as_assembly_gate_status",
            "",
        ),
        "promoted": row.get("read_terminal_mate_union_rescue_replay_as_assembly", ""),
        "appended_records": row.get(
            "read_terminal_mate_union_rescue_replay_appended_records",
            "",
        ),
        "input_assembly_stitched_records": row.get(
            "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records",
            "",
        ),
        "terminal_kmer_extend_records": row.get(
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records",
            "",
        ),
        "contained_output_pruned_records": row.get(
            "read_terminal_mate_union_rescue_replay_contained_output_pruned_records",
            "",
        ),
        "summary": str(path),
    }
    for base, replay, delta in [
        ("base_full_plus", "replay_full_plus", "delta_full_plus"),
        ("base_partial_or_full", "replay_partial_or_full", "delta_partial_or_full"),
        ("base_mean_coverage", "replay_mean_coverage", "delta_mean_coverage"),
        ("base_kmer_precision", "replay_kmer_precision", "delta_kmer_precision"),
        ("base_uncontained", "replay_uncontained", "delta_uncontained"),
        ("base_path_chimeric_rate", "replay_path_chimeric_rate", "delta_path_chimeric_rate"),
    ]:
        out[delta] = delta_value(out.get(replay, ""), out.get(base, ""))
    return out


def delta_value(current: str, baseline: str) -> str:
    try:
        return format_number(float(current) - float(baseline))
    except ValueError:
        return ""


def mib(value: str) -> str:
    try:
        return format_number(float(value) / 1048576.0)
    except ValueError:
        return ""


def format_number(value: float) -> str:
    return f"{value:.12g}"


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_markdown(path: Path, rows: list[dict[str, str]]) -> None:
    columns = [
        "label",
        "gate_status",
        "delta_full_plus",
        "delta_partial_or_full",
        "delta_path_chimeric_rate",
        "input_assembly_stitched_records",
        "terminal_kmer_extend_records",
        "promoted",
    ]
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |",
    ]
    for row in rows:
        lines.append("| " + " | ".join(row.get(column, "") for column in columns) + " |")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
