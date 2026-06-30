#!/usr/bin/env python3
"""Summarize MinTx approximate path-overlap candidate diagnostics."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable


DEFAULT_SOLID_FRACTION_CUTS = "0.1,0.25,0.5,0.75,1.0"
DEFAULT_OVERLAP_CUTS = "15,20,30,60"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("tsv", nargs="+", help="Approximate overlap candidate TSV file(s).")
    parser.add_argument("--out", help="Write summary TSV here instead of stdout.")
    parser.add_argument(
        "--solid-fraction-cuts",
        default=DEFAULT_SOLID_FRACTION_CUTS,
        help="Comma-separated strict solid-fraction cutoffs for selected candidates.",
    )
    parser.add_argument(
        "--overlap-cuts",
        default=DEFAULT_OVERLAP_CUTS,
        help="Comma-separated strict overlap cutoffs for selected candidates.",
    )
    args = parser.parse_args()

    solid_fraction_cuts = parse_float_list(args.solid_fraction_cuts)
    overlap_cuts = parse_int_list(args.overlap_cuts)
    summaries = []
    for path_text in args.tsv:
        summaries.extend(
            summarize_file(Path(path_text), solid_fraction_cuts, overlap_cuts)
        )

    handle = open(args.out, "w", newline="") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(
            handle,
            fieldnames=summary_fields(solid_fraction_cuts, overlap_cuts),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(summaries)
    finally:
        if args.out:
            handle.close()
    return 0


def parse_float_list(text: str) -> list[float]:
    values = [float(part) for part in text.split(",") if part.strip()]
    return sorted(dict.fromkeys(values))


def parse_int_list(text: str) -> list[int]:
    values = [int(part) for part in text.split(",") if part.strip()]
    return sorted(dict.fromkeys(values))


def summary_fields(
    solid_fraction_cuts: Iterable[float], overlap_cuts: Iterable[int]
) -> list[str]:
    fields = [
        "source",
        "phase",
        "rows",
        "selected",
        "selected_compatible",
        "selected_noncompatible",
        "selected_pair_support_zero",
        "selected_pair_support_positive",
        "selected_overlap_min",
        "selected_overlap_max",
        "selected_solid_fraction_min",
        "selected_solid_fraction_mean",
        "selected_left_bridge_support_sum_zero",
        "selected_right_bridge_support_sum_zero",
        "selected_both_bridge_support_sum_zero",
        "selected_either_bridge_support_sum_zero",
        "selected_left_graph_fill_fraction_positive",
        "selected_right_graph_fill_fraction_positive",
        "selected_either_graph_fill_fraction_positive",
        "selected_left_graph_fill_fraction_mean",
        "selected_right_graph_fill_fraction_mean",
        "selected_left_mean_cov_mean",
        "selected_right_mean_cov_mean",
        "selected_left_source_count_mean",
        "selected_right_source_count_mean",
    ]
    for cutoff in overlap_cuts:
        fields.append(f"selected_overlap_lt_{cutoff}")
    for cutoff in solid_fraction_cuts:
        fields.append(f"selected_solid_fraction_lt_{cut_label(cutoff)}")
    for fraction_cutoff in solid_fraction_cuts:
        fraction_label = cut_label(fraction_cutoff)
        for overlap_cutoff in overlap_cuts:
            fields.append(
                f"selected_solid_fraction_lt_{fraction_label}_overlap_lt_{overlap_cutoff}"
            )
    return fields


def cut_label(value: float) -> str:
    return f"{value:g}".replace(".", "p").replace("-", "m")


def summarize_file(
    path: Path, solid_fraction_cuts: list[float], overlap_cuts: list[int]
) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    grouped["all"] = rows
    for row in rows:
        grouped[row.get("phase", "") or "unknown"].append(row)

    summaries = []
    for phase in sorted(grouped, key=phase_sort_key):
        summaries.append(
            summarize_rows(path, phase, grouped[phase], solid_fraction_cuts, overlap_cuts)
        )
    return summaries


def phase_sort_key(phase: str) -> tuple[int, str]:
    return (0 if phase == "all" else 1, phase)


def summarize_rows(
    path: Path,
    phase: str,
    rows: list[dict[str, str]],
    solid_fraction_cuts: list[float],
    overlap_cuts: list[int],
) -> dict[str, str]:
    selected = [row for row in rows if parse_bool(row.get("selected", ""))]
    overlaps = [parse_int(row.get("overlap", "0")) for row in selected]
    solid_fractions = [
        parse_float(row.get("solid_fraction", "0.0")) for row in selected
    ]
    summary = {
        "source": str(path),
        "phase": phase,
        "rows": str(len(rows)),
        "selected": str(len(selected)),
        "selected_compatible": str(
            sum(parse_bool(row.get("path_compatible", "")) for row in selected)
        ),
        "selected_noncompatible": str(
            sum(not parse_bool(row.get("path_compatible", "")) for row in selected)
        ),
        "selected_pair_support_zero": str(
            sum(parse_int(row.get("cross_pair_support", "0")) == 0 for row in selected)
        ),
        "selected_pair_support_positive": str(
            sum(parse_int(row.get("cross_pair_support", "0")) > 0 for row in selected)
        ),
        "selected_overlap_min": str(min(overlaps)) if overlaps else "",
        "selected_overlap_max": str(max(overlaps)) if overlaps else "",
        "selected_solid_fraction_min": format_float(min(solid_fractions))
        if solid_fractions
        else "",
        "selected_solid_fraction_mean": format_float(mean(solid_fractions))
        if solid_fractions
        else "",
        "selected_left_bridge_support_sum_zero": optional_count(
            selected, "left_bridge_support_sum", parse_int, lambda value: value == 0
        ),
        "selected_right_bridge_support_sum_zero": optional_count(
            selected, "right_bridge_support_sum", parse_int, lambda value: value == 0
        ),
        "selected_both_bridge_support_sum_zero": optional_pair_count(
            selected,
            "left_bridge_support_sum",
            "right_bridge_support_sum",
            parse_int,
            lambda left, right: left == 0 and right == 0,
        ),
        "selected_either_bridge_support_sum_zero": optional_pair_count(
            selected,
            "left_bridge_support_sum",
            "right_bridge_support_sum",
            parse_int,
            lambda left, right: left == 0 or right == 0,
        ),
        "selected_left_graph_fill_fraction_positive": optional_count(
            selected,
            "left_graph_fill_fraction",
            parse_float,
            lambda value: value > 0.0,
        ),
        "selected_right_graph_fill_fraction_positive": optional_count(
            selected,
            "right_graph_fill_fraction",
            parse_float,
            lambda value: value > 0.0,
        ),
        "selected_either_graph_fill_fraction_positive": optional_pair_count(
            selected,
            "left_graph_fill_fraction",
            "right_graph_fill_fraction",
            parse_float,
            lambda left, right: left > 0.0 or right > 0.0,
        ),
        "selected_left_graph_fill_fraction_mean": optional_mean(
            selected, "left_graph_fill_fraction", parse_float
        ),
        "selected_right_graph_fill_fraction_mean": optional_mean(
            selected, "right_graph_fill_fraction", parse_float
        ),
        "selected_left_mean_cov_mean": optional_mean(
            selected, "left_mean_cov", parse_float
        ),
        "selected_right_mean_cov_mean": optional_mean(
            selected, "right_mean_cov", parse_float
        ),
        "selected_left_source_count_mean": optional_mean(
            selected, "left_source_count", parse_float
        ),
        "selected_right_source_count_mean": optional_mean(
            selected, "right_source_count", parse_float
        ),
    }
    for cutoff in overlap_cuts:
        summary[f"selected_overlap_lt_{cutoff}"] = str(
            sum(parse_int(row.get("overlap", "0")) < cutoff for row in selected)
        )
    for cutoff in solid_fraction_cuts:
        label = cut_label(cutoff)
        summary[f"selected_solid_fraction_lt_{label}"] = str(
            sum(parse_float(row.get("solid_fraction", "0.0")) < cutoff for row in selected)
        )
    for fraction_cutoff in solid_fraction_cuts:
        fraction_label = cut_label(fraction_cutoff)
        for overlap_cutoff in overlap_cuts:
            summary[
                f"selected_solid_fraction_lt_{fraction_label}_overlap_lt_{overlap_cutoff}"
            ] = str(
                sum(
                    parse_float(row.get("solid_fraction", "0.0")) < fraction_cutoff
                    and parse_int(row.get("overlap", "0")) < overlap_cutoff
                    for row in selected
                )
            )
    return summary


def parse_bool(value: str) -> bool:
    return value.lower() == "true"


def optional_values(
    rows: list[dict[str, str]], field: str, parser
) -> list[int | float] | None:
    values = []
    seen = False
    for row in rows:
        if field not in row:
            continue
        value = row.get(field, "")
        if value == "":
            continue
        seen = True
        values.append(parser(value))
    return values if seen else None


def optional_count(rows: list[dict[str, str]], field: str, parser, predicate) -> str:
    values = optional_values(rows, field, parser)
    if values is None:
        return ""
    return str(sum(predicate(value) for value in values))


def optional_pair_count(
    rows: list[dict[str, str]], left_field: str, right_field: str, parser, predicate
) -> str:
    seen = False
    count = 0
    for row in rows:
        if left_field not in row or right_field not in row:
            continue
        left_value = row.get(left_field, "")
        right_value = row.get(right_field, "")
        if left_value == "" or right_value == "":
            continue
        seen = True
        if predicate(parser(left_value), parser(right_value)):
            count += 1
    return str(count) if seen else ""


def optional_mean(rows: list[dict[str, str]], field: str, parser) -> str:
    values = optional_values(rows, field, parser)
    if values is None:
        return ""
    return format_float(mean(values))


def parse_int(value: str) -> int:
    return int(value or "0")


def parse_float(value: str) -> float:
    return float(value or "0.0")


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
