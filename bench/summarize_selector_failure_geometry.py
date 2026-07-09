#!/usr/bin/env python3
"""Summarize gap geometry for selector-hit and selector-missed target genes."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case-summary",
        required=True,
        type=Path,
        help="scan_near_below_positive_cases summary TSV",
    )
    parser.add_argument(
        "--pair-panel",
        required=True,
        type=Path,
        help="combined pair bridge selector panel TSV",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--observed-threshold", type=float, default=7.0)
    parser.add_argument("--coverage-ratio-threshold", type=float, default=2.82176)
    parser.add_argument("--effective-score-threshold", type=float, default=1184.0)
    args = parser.parse_args()

    pair_rows = {
        row["panel_gene_id"]: row
        for row in read_tsv(args.pair_panel)
    }
    rows: list[dict[str, str]] = []
    for case in read_tsv(args.case_summary):
        dataset = dataset_label(case["case"])
        for target in read_tsv(Path(case["near_below_targets"])):
            gene = target.get("output_gene", "")
            pair = pair_rows.get(f"{dataset}:{gene}", {})
            rows.append(target_geometry_row(dataset, case, target, pair, args))
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def target_geometry_row(
    dataset: str,
    case: dict[str, str],
    target: dict[str, str],
    pair: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    observed = as_float(pair.get("observed_bridge_pairs", "0"))
    coverage_ratio = as_float(pair.get("max_pair_coverage_ratio", "0"))
    effective = as_float(pair.get("effective_pair_bridge_score", "0"))
    hit_observed = observed >= args.observed_threshold
    hit_cov = hit_observed and coverage_ratio >= args.coverage_ratio_threshold
    hit_eff = hit_observed and effective >= args.effective_score_threshold
    internal = ints(target.get("near_target_internal_missing_kmers", ""))
    left = ints(target.get("near_target_left_missing_kmers", ""))
    right = ints(target.get("near_target_right_missing_kmers", ""))
    runs = ints(target.get("near_target_covered_runs", ""))
    main_internal = ints(target.get("near_target_main_internal_kmers", ""))
    contributing_counts = [
        len([record for record in item.split(":", 1)[1].split(",") if record])
        for item in target.get("near_target_contributing_records", "").split(";")
        if ":" in item
    ]
    return {
        "dataset": dataset,
        "case": case.get("case", ""),
        "output_gene": target.get("output_gene", ""),
        "near_target_count": target.get("near_target_count", "0"),
        "recommended_action": target.get("recommended_action", ""),
        "records": target.get("records", ""),
        "max_internal_missing_kmers": str(max(internal, default=0)),
        "max_terminal_missing_kmers": str(max((l + r for l, r in zip_pad(left, right)), default=0)),
        "max_covered_runs": str(max(runs, default=0)),
        "max_main_internal_kmers": str(max(main_internal, default=0)),
        "min_near_fraction": target.get("min_near_fraction", ""),
        "max_missing_fraction": target.get("max_missing_fraction", ""),
        "max_contributing_records": str(max(contributing_counts, default=0)),
        "observed_bridge_pairs": fmt(observed),
        "max_pair_coverage_ratio": fmt(coverage_ratio),
        "effective_pair_bridge_score": fmt(effective),
        "hit_observed_ge_threshold": bool_text(hit_observed),
        "hit_observed_and_coverage_ratio": bool_text(hit_cov),
        "hit_observed_and_effective_score": bool_text(hit_eff),
    }


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups = [("all_targets", rows)]
    for field in [
        "hit_observed_ge_threshold",
        "hit_observed_and_coverage_ratio",
        "hit_observed_and_effective_score",
    ]:
        groups.append((f"{field}=1", [row for row in rows if row[field] == "1"]))
        groups.append((f"{field}=0", [row for row in rows if row[field] == "0"]))
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    internal_actions = [row for row in rows if row["recommended_action"] == "internal_bridge_or_patch"]
    terminal_actions = [row for row in rows if row["recommended_action"] == "terminal_extend"]
    return {
        "group": name,
        "target_genes": str(len(rows)),
        "internal_action_genes": str(len(internal_actions)),
        "terminal_action_genes": str(len(terminal_actions)),
        "mean_records": fmt(mean(as_float(row["records"]) for row in rows)),
        "mean_max_internal_missing_kmers": fmt(
            mean(as_float(row["max_internal_missing_kmers"]) for row in rows)
        ),
        "mean_max_terminal_missing_kmers": fmt(
            mean(as_float(row["max_terminal_missing_kmers"]) for row in rows)
        ),
        "mean_max_covered_runs": fmt(mean(as_float(row["max_covered_runs"]) for row in rows)),
        "mean_max_main_internal_kmers": fmt(
            mean(as_float(row["max_main_internal_kmers"]) for row in rows)
        ),
        "mean_max_contributing_records": fmt(
            mean(as_float(row["max_contributing_records"]) for row in rows)
        ),
        "mean_observed_bridge_pairs": fmt(
            mean(as_float(row["observed_bridge_pairs"]) for row in rows)
        ),
        "mean_effective_pair_bridge_score": fmt(
            mean(as_float(row["effective_pair_bridge_score"]) for row in rows)
        ),
    }


def dataset_label(case: str) -> str:
    return case.replace("cycle809_conservative_sequence_terminal_pair_validation/", "c809_").replace(
        "/", "_"
    )


def ints(value: str) -> list[int]:
    parsed = []
    for item in value.split(","):
        if not item:
            continue
        try:
            parsed.append(int(float(item)))
        except ValueError:
            pass
    return parsed


def zip_pad(left: list[int], right: list[int]) -> list[tuple[int, int]]:
    size = max(len(left), len(right))
    return [
        (left[idx] if idx < len(left) else 0, right[idx] if idx < len(right) else 0)
        for idx in range(size)
    ]


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def bool_text(value: bool) -> str:
    return "1" if value else "0"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


DETAIL_FIELDS = [
    "dataset",
    "case",
    "output_gene",
    "near_target_count",
    "recommended_action",
    "records",
    "max_internal_missing_kmers",
    "max_terminal_missing_kmers",
    "max_covered_runs",
    "max_main_internal_kmers",
    "min_near_fraction",
    "max_missing_fraction",
    "max_contributing_records",
    "observed_bridge_pairs",
    "max_pair_coverage_ratio",
    "effective_pair_bridge_score",
    "hit_observed_ge_threshold",
    "hit_observed_and_coverage_ratio",
    "hit_observed_and_effective_score",
]


SUMMARY_FIELDS = [
    "group",
    "target_genes",
    "internal_action_genes",
    "terminal_action_genes",
    "mean_records",
    "mean_max_internal_missing_kmers",
    "mean_max_terminal_missing_kmers",
    "mean_max_covered_runs",
    "mean_max_main_internal_kmers",
    "mean_max_contributing_records",
    "mean_observed_bridge_pairs",
    "mean_effective_pair_bridge_score",
]


if __name__ == "__main__":
    raise SystemExit(main())
