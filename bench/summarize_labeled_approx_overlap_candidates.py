#!/usr/bin/env python3
"""Summarize truth-labeled approximate-overlap candidate diagnostics."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path
from typing import Callable, Iterable


SAFE_CLASSES = {"contained", "kmer_supported_single_group"}
CLASS_FIELDS = [
    "contained",
    "kmer_supported_single_group",
    "kmer_mixed",
    "unsupported",
    "missing_sequence",
]


class Rule:
    def __init__(self, name: str, predicate: Callable[[dict[str, str]], bool]):
        self.name = name
        self.predicate = predicate


RULES = [
    Rule("pair0", lambda row: parse_int(row.get("cross_pair_support", "0")) == 0),
    Rule("overlap_lt20", lambda row: parse_int(row.get("overlap", "0")) < 20),
    Rule("overlap_lt30", lambda row: parse_int(row.get("overlap", "0")) < 30),
    Rule("solid_lt0p25", lambda row: parse_float(row.get("solid_fraction", "0")) < 0.25),
    Rule("solid_lt0p5", lambda row: parse_float(row.get("solid_fraction", "0")) < 0.5),
    Rule(
        "pair0_and_solid_lt0p5",
        lambda row: parse_int(row.get("cross_pair_support", "0")) == 0
        and parse_float(row.get("solid_fraction", "0")) < 0.5,
    ),
    Rule(
        "pair0_or_solid_lt0p5",
        lambda row: parse_int(row.get("cross_pair_support", "0")) == 0
        or parse_float(row.get("solid_fraction", "0")) < 0.5,
    ),
    Rule(
        "either_source_bridge0",
        lambda row: optional_int(row, "left_bridge_support_sum") == 0
        or optional_int(row, "right_bridge_support_sum") == 0,
    ),
    Rule(
        "either_graph_fill_positive",
        lambda row: parse_float(row.get("left_graph_fill_fraction", "0")) > 0.0
        or parse_float(row.get("right_graph_fill_fraction", "0")) > 0.0,
    ),
    Rule(
        "short20_pair0",
        lambda row: parse_int(row.get("overlap", "0")) < 20
        and parse_int(row.get("cross_pair_support", "0")) == 0,
    ),
    Rule(
        "short20_pair0_or_solid_lt0p5",
        lambda row: parse_int(row.get("overlap", "0")) < 20
        and (
            parse_int(row.get("cross_pair_support", "0")) == 0
            or parse_float(row.get("solid_fraction", "0")) < 0.5
        ),
    ),
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("tsv", nargs="+", help="truth-labeled candidate TSV file(s)")
    parser.add_argument("--out", help="write summary TSV here instead of stdout")
    parser.add_argument(
        "--combined-source-name",
        default="all_inputs",
        help="source label for the aggregate row when multiple TSVs are provided",
    )
    args = parser.parse_args()

    per_file = []
    all_rows = []
    for path_text in args.tsv:
        path = Path(path_text)
        rows = read_rows(path)
        all_rows.extend(rows)
        per_file.extend(summarize_grouped(str(path), rows))

    summaries = list(per_file)
    if len(args.tsv) > 1:
        summaries.extend(summarize_grouped(args.combined_source_name, all_rows))

    handle = open(args.out, "w", newline="") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(
            handle,
            fieldnames=summary_fields(RULES),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(summaries)
    finally:
        if args.out:
            handle.close()
    return 0


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def summarize_grouped(source: str, rows: list[dict[str, str]]) -> list[dict[str, str]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    grouped["all"] = rows
    for row in rows:
        grouped[row.get("phase", "") or "unknown"].append(row)
    return [
        summarize_rows(source, phase, grouped[phase])
        for phase in sorted(grouped, key=phase_sort_key)
    ]


def phase_sort_key(phase: str) -> tuple[int, str]:
    return (0 if phase == "all" else 1, phase)


def summary_fields(rules: Iterable[Rule]) -> list[str]:
    fields = [
        "source",
        "phase",
        "rows",
        "selected",
        "unselected",
        "selected_safe",
        "selected_unsafe",
        "selected_safe_fraction",
        "selected_unsafe_fraction",
        "unselected_safe",
        "unselected_unsafe",
        "unselected_safe_fraction",
        "unselected_unsafe_fraction",
    ]
    for prefix in ["selected", "unselected"]:
        for klass in CLASS_FIELDS:
            fields.append(f"{prefix}_{klass}")
    for rule in rules:
        fields.extend(
            [
                f"rule_{rule.name}_selected_rejected",
                f"rule_{rule.name}_selected_safe_rejected",
                f"rule_{rule.name}_selected_unsafe_rejected",
                f"rule_{rule.name}_selected_safe_loss",
                f"rule_{rule.name}_selected_unsafe_recall",
                f"rule_{rule.name}_selected_unsafe_minus_safe",
            ]
        )
    return fields


def summarize_rows(source: str, phase: str, rows: list[dict[str, str]]) -> dict[str, str]:
    selected = [row for row in rows if parse_bool(row.get("selected", ""))]
    unselected = [row for row in rows if not parse_bool(row.get("selected", ""))]
    selected_safe = [row for row in selected if is_safe(row)]
    selected_unsafe = [row for row in selected if not is_safe(row)]
    unselected_safe = [row for row in unselected if is_safe(row)]
    unselected_unsafe = [row for row in unselected if not is_safe(row)]
    summary = {
        "source": source,
        "phase": phase,
        "rows": str(len(rows)),
        "selected": str(len(selected)),
        "unselected": str(len(unselected)),
        "selected_safe": str(len(selected_safe)),
        "selected_unsafe": str(len(selected_unsafe)),
        "selected_safe_fraction": format_float(ratio(len(selected_safe), len(selected))),
        "selected_unsafe_fraction": format_float(ratio(len(selected_unsafe), len(selected))),
        "unselected_safe": str(len(unselected_safe)),
        "unselected_unsafe": str(len(unselected_unsafe)),
        "unselected_safe_fraction": format_float(ratio(len(unselected_safe), len(unselected))),
        "unselected_unsafe_fraction": format_float(
            ratio(len(unselected_unsafe), len(unselected))
        ),
    }
    for prefix, subset in [("selected", selected), ("unselected", unselected)]:
        class_counts = count_classes(subset)
        for klass in CLASS_FIELDS:
            summary[f"{prefix}_{klass}"] = str(class_counts[klass])
    for rule in RULES:
        rejected = [row for row in selected if rule.predicate(row)]
        rejected_safe = [row for row in selected_safe if rule.predicate(row)]
        rejected_unsafe = [row for row in selected_unsafe if rule.predicate(row)]
        summary[f"rule_{rule.name}_selected_rejected"] = str(len(rejected))
        summary[f"rule_{rule.name}_selected_safe_rejected"] = str(len(rejected_safe))
        summary[f"rule_{rule.name}_selected_unsafe_rejected"] = str(len(rejected_unsafe))
        summary[f"rule_{rule.name}_selected_safe_loss"] = format_float(
            ratio(len(rejected_safe), len(selected_safe))
        )
        summary[f"rule_{rule.name}_selected_unsafe_recall"] = format_float(
            ratio(len(rejected_unsafe), len(selected_unsafe))
        )
        summary[f"rule_{rule.name}_selected_unsafe_minus_safe"] = str(
            len(rejected_unsafe) - len(rejected_safe)
        )
    return summary


def count_classes(rows: list[dict[str, str]]) -> dict[str, int]:
    counts = {klass: 0 for klass in CLASS_FIELDS}
    for row in rows:
        klass = row.get("candidate_truth_class", "")
        if klass in counts:
            counts[klass] += 1
    return counts


def is_safe(row: dict[str, str]) -> bool:
    safe = row.get("candidate_truth_safe", "")
    if safe:
        return parse_bool(safe)
    return row.get("candidate_truth_class", "") in SAFE_CLASSES


def parse_bool(value: str) -> bool:
    return value.lower() in {"1", "true", "yes"}


def optional_int(row: dict[str, str], key: str) -> int | None:
    value = row.get(key, "")
    if value == "":
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def parse_int(value: str) -> int:
    try:
        return int(float(value))
    except ValueError:
        return 0


def parse_float(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
