#!/usr/bin/env python3
"""Evaluate truth-free exact-block trim rules against calibration feature TSVs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUMMARY_FIELDS = [
    "cycle",
    "dataset",
    "rows",
    "oracle_selected",
    "rule_selected",
    "true_positive",
    "false_positive",
    "false_negative",
    "precision",
    "recall",
    "min_transcript_fraction",
    "min_record_fraction",
    "min_best_other_jaccard",
    "max_trim_bases",
    "max_terminal_overhang_to_body_ratio",
    "require_adjacent_read_support",
]

SELECTED_FIELDS = [
    "cycle",
    "dataset",
    "rule_selected",
    "oracle_selected",
    "rule_reason",
    "transcript",
    "status",
    "source_record",
    "trim_left",
    "trim_right",
    "exact_block_transcript_fraction",
    "exact_block_record_fraction",
    "left_trim_read_kmer_mean",
    "left_next_read_kmer_mean",
    "right_trim_read_kmer_mean",
    "right_prev_read_kmer_mean",
    "body_read_kmer_mean",
    "terminal_overhang_to_body_ratio",
    "best_other_kmer_jaccard",
    "best_other_record",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--features",
        action="append",
        required=True,
        help="DATASET=features.tsv; repeatable",
    )
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--selected-out", required=True)
    parser.add_argument("--cycle", default="660")
    parser.add_argument("--min-transcript-fraction", type=float, default=0.9)
    parser.add_argument("--min-record-fraction", type=float, default=0.95)
    parser.add_argument("--min-best-other-jaccard", type=float, default=0.95)
    parser.add_argument("--max-trim-bases", type=int, default=200)
    parser.add_argument("--max-terminal-overhang-to-body-ratio", type=float, default=0.05)
    parser.add_argument("--require-adjacent-read-support", action="store_true", default=True)
    parser.add_argument("--allow-missing-adjacent-read-support", action="store_false", dest="require_adjacent_read_support")
    args = parser.parse_args()

    summary_rows = []
    selected_rows = []
    for spec in args.features:
        dataset, path = parse_spec(spec)
        rows = read_tsv(path)
        calls = [evaluate_row(row, args) for row in rows]
        oracle = [row.get("selected_by_oracle_gate") == "1" for row in rows]
        rule = [call.selected for call in calls]
        tp = sum(o and r for o, r in zip(oracle, rule))
        fp = sum((not o) and r for o, r in zip(oracle, rule))
        fn = sum(o and (not r) for o, r in zip(oracle, rule))
        summary_rows.append(
            {
                "cycle": args.cycle,
                "dataset": dataset,
                "rows": str(len(rows)),
                "oracle_selected": str(sum(oracle)),
                "rule_selected": str(sum(rule)),
                "true_positive": str(tp),
                "false_positive": str(fp),
                "false_negative": str(fn),
                "precision": format_float(tp / (tp + fp) if tp + fp else 0.0),
                "recall": format_float(tp / (tp + fn) if tp + fn else 0.0),
                "min_transcript_fraction": str(args.min_transcript_fraction),
                "min_record_fraction": str(args.min_record_fraction),
                "min_best_other_jaccard": str(args.min_best_other_jaccard),
                "max_trim_bases": str(args.max_trim_bases),
                "max_terminal_overhang_to_body_ratio": str(
                    args.max_terminal_overhang_to_body_ratio
                ),
                "require_adjacent_read_support": str(int(args.require_adjacent_read_support)),
            }
        )
        for row, call, oracle_selected in zip(rows, calls, oracle):
            if call.selected or oracle_selected:
                selected_rows.append(
                    {
                        "cycle": args.cycle,
                        "dataset": dataset,
                        "rule_selected": str(int(call.selected)),
                        "oracle_selected": str(int(oracle_selected)),
                        "rule_reason": call.reason,
                        **{field: row.get(field, "") for field in SELECTED_FIELDS[5:]},
                    }
                )

    write_tsv(Path(args.summary_out), summary_rows, SUMMARY_FIELDS)
    write_tsv(Path(args.selected_out), selected_rows, SELECTED_FIELDS)
    return 0


class RuleCall:
    def __init__(self, selected: bool, reason: str) -> None:
        self.selected = selected
        self.reason = reason


def evaluate_row(row: dict[str, str], args: argparse.Namespace) -> RuleCall:
    trim_left = parse_float(row.get("trim_left", "0"))
    trim_right = parse_float(row.get("trim_right", "0"))
    max_trim = max(trim_left, trim_right)
    if trim_left <= 0 and trim_right <= 0:
        return RuleCall(False, "no_trim")
    if max_trim > args.max_trim_bases:
        return RuleCall(False, "trim_too_long")
    if parse_float(row.get("exact_block_transcript_fraction", "")) < args.min_transcript_fraction:
        return RuleCall(False, "low_transcript_fraction")
    if parse_float(row.get("exact_block_record_fraction", "")) < args.min_record_fraction:
        return RuleCall(False, "low_record_fraction")
    if parse_float(row.get("best_other_kmer_jaccard", "")) < args.min_best_other_jaccard:
        return RuleCall(False, "low_best_other_jaccard")
    body_mean = parse_float(row.get("body_read_kmer_mean", "0"))
    if body_mean <= 0:
        return RuleCall(False, "no_body_read_support")
    ratio = parse_float(row.get("terminal_overhang_to_body_ratio", "0"))
    if ratio > args.max_terminal_overhang_to_body_ratio:
        return RuleCall(False, "terminal_overhang_supported")
    if args.require_adjacent_read_support:
        if trim_left > 0 and parse_float(row.get("left_next_read_kmer_mean", "0")) <= 0:
            return RuleCall(False, "no_left_adjacent_read_support")
        if trim_right > 0 and parse_float(row.get("right_prev_read_kmer_mean", "0")) <= 0:
            return RuleCall(False, "no_right_adjacent_read_support")
    return RuleCall(True, "pass")


def parse_spec(spec: str) -> tuple[str, Path]:
    if "=" not in spec:
        raise SystemExit(f"--features must be DATASET=PATH: {spec}")
    dataset, raw_path = spec.split("=", 1)
    if not dataset or not raw_path:
        raise SystemExit(f"--features must be DATASET=PATH: {spec}")
    return dataset, Path(raw_path)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return 0.0


def format_float(value: float) -> str:
    return f"{value:.6g}"


if __name__ == "__main__":
    raise SystemExit(main())
