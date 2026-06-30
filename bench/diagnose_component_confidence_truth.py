#!/usr/bin/env python3
"""Join MinTx component confidence rows with simulated per-record truth labels."""

from __future__ import annotations

import argparse
import csv
from collections.abc import Callable
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--confidence", required=True, help="mintx.component_confidence.tsv")
    parser.add_argument("--per-record", required=True, help="evaluate_sim.py --per-record-out TSV")
    parser.add_argument("--out", required=True, help="joined record-level TSV")
    parser.add_argument("--summary-out", help="optional tier-level summary TSV")
    parser.add_argument(
        "--filter-summary-out",
        help="optional truth-labeled summary of simple confidence filter candidates",
    )
    args = parser.parse_args()

    confidence_rows = read_tsv(Path(args.confidence))
    record_rows = {row["record"]: row for row in read_tsv(Path(args.per_record))}
    joined = join_rows(confidence_rows, record_rows)
    write_tsv(Path(args.out), joined, joined_fields(confidence_rows, record_rows))
    if args.summary_out:
        write_tsv(Path(args.summary_out), summarize_by_tier(joined), summary_fields())
    if args.filter_summary_out:
        write_tsv(
            Path(args.filter_summary_out),
            summarize_filter_candidates(joined),
            filter_summary_fields(),
        )
    return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def join_rows(
    confidence_rows: list[dict[str, str]], record_rows: dict[str, dict[str, str]]
) -> list[dict[str, str]]:
    joined = []
    for row in confidence_rows:
        record_id = row.get("record_id", "")
        truth = record_rows.get(record_id, {})
        merged = dict(row)
        for key in [
            "status",
            "contained_in_truth",
            "reverse_complement_contained",
            "contains_truth",
            "hit_transcripts",
            "hit_genes",
            "hit_copy_groups",
            "copy_ambiguous",
            "max_truth_fraction",
            "record_kmers",
            "truth_kmer_hits",
            "truth_kmer_precision",
            "best_truth_kmer_transcript",
            "best_truth_kmer_coverage",
            "contained_truth_transcripts",
            "hits",
        ]:
            merged[f"truth_{key}"] = truth.get(key, "")
        joined.append(merged)
    return joined


def joined_fields(
    confidence_rows: list[dict[str, str]], record_rows: dict[str, dict[str, str]]
) -> list[str]:
    confidence_fields = list(confidence_rows[0].keys()) if confidence_rows else []
    truth_fields = [
        "truth_status",
        "truth_contained_in_truth",
        "truth_reverse_complement_contained",
        "truth_contains_truth",
        "truth_hit_transcripts",
        "truth_hit_genes",
        "truth_hit_copy_groups",
        "truth_copy_ambiguous",
        "truth_max_truth_fraction",
        "truth_record_kmers",
        "truth_truth_kmer_hits",
        "truth_truth_kmer_precision",
        "truth_best_truth_kmer_transcript",
        "truth_best_truth_kmer_coverage",
        "truth_contained_truth_transcripts",
        "truth_hits",
    ]
    return confidence_fields + [field for field in truth_fields if field not in confidence_fields]


def summarize_by_tier(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        groups.setdefault(row.get("tier", ""), []).append(row)
    summary = []
    for tier, items in sorted(groups.items()):
        records = len(items)
        truth_contained = sum(flag(row.get("truth_contained_in_truth")) for row in items)
        contains_truth = sum(flag(row.get("truth_contains_truth")) for row in items)
        uncontained = sum(1 for row in items if row.get("truth_status") == "uncontained")
        summary.append(
            {
                "tier": tier,
                "records": str(records),
                "truth_contained_records": str(truth_contained),
                "truth_contained_fraction": format_float(ratio(truth_contained, records)),
                "truth_containing_records": str(contains_truth),
                "truth_containing_fraction": format_float(ratio(contains_truth, records)),
                "uncontained_records": str(uncontained),
                "uncontained_fraction": format_float(ratio(uncontained, records)),
                "copy_ambiguous_records": str(
                    sum(flag(row.get("truth_copy_ambiguous")) for row in items)
                ),
                "truth_kmer_precision_median": format_float(
                    median_numeric(items, "truth_truth_kmer_precision")
                ),
                "best_truth_kmer_coverage_median": format_float(
                    median_numeric(items, "truth_best_truth_kmer_coverage")
                ),
                "score_median": format_float(median_numeric(items, "score")),
                "pair_consistency_rate_median": format_float(
                    median_numeric(items, "pair_consistency_rate")
                ),
                "long_pair_rate_median": format_float(median_numeric(items, "long_pair_rate")),
                "fit_abundance_fraction_median": format_float(
                    median_numeric(items, "fit_abundance_fraction")
                ),
                "fit_residual_fraction_median": format_float(
                    median_numeric(items, "fit_residual_fraction")
                ),
            }
        )
    return summary


def summary_fields() -> list[str]:
    return [
        "tier",
        "records",
        "truth_contained_records",
        "truth_contained_fraction",
        "truth_containing_records",
        "truth_containing_fraction",
        "uncontained_records",
        "uncontained_fraction",
        "copy_ambiguous_records",
        "truth_kmer_precision_median",
        "best_truth_kmer_coverage_median",
        "score_median",
        "pair_consistency_rate_median",
        "long_pair_rate_median",
        "fit_abundance_fraction_median",
        "fit_residual_fraction_median",
    ]


def summarize_filter_candidates(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    candidates = confidence_filter_candidates()
    summaries = []
    records = len(rows)
    uncontained = sum(1 for row in rows if is_uncontained(row))
    truth_supported = sum(1 for row in rows if is_truth_supported(row))
    for name, predicate in candidates:
        dropped = [row for row in rows if predicate(row)]
        if not dropped:
            continue
        dropped_records = len(dropped)
        dropped_uncontained = sum(1 for row in dropped if is_uncontained(row))
        dropped_truth_supported = sum(1 for row in dropped if is_truth_supported(row))
        summaries.append(
            {
                "filter": name,
                "records": str(records),
                "dropped_records": str(dropped_records),
                "kept_records": str(records - dropped_records),
                "uncontained_records": str(uncontained),
                "dropped_uncontained_records": str(dropped_uncontained),
                "uncontained_drop_rate": format_float(
                    ratio(dropped_uncontained, uncontained)
                ),
                "truth_supported_records": str(truth_supported),
                "dropped_truth_supported_records": str(dropped_truth_supported),
                "truth_supported_drop_rate": format_float(
                    ratio(dropped_truth_supported, truth_supported)
                ),
                "drop_precision": format_float(ratio(dropped_uncontained, dropped_records)),
                "score": format_float(
                    ratio(dropped_uncontained, uncontained)
                    - ratio(dropped_truth_supported, truth_supported)
                ),
            }
        )
    summaries.sort(
        key=lambda row: (
            -numeric_or_zero(row["score"]),
            -numeric_or_zero(row["uncontained_drop_rate"]),
            numeric_or_zero(row["truth_supported_drop_rate"]),
            row["filter"],
        )
    )
    for rank, row in enumerate(summaries, start=1):
        row["rank"] = str(rank)
    return summaries


def confidence_filter_candidates() -> list[tuple[str, Callable[[dict[str, str]], bool]]]:
    candidates = []
    tier_groups = {
        "soft": {"soft"},
        "soft_or_normal": {"soft", "normal"},
        "any": None,
    }
    for tier_name, tiers in tier_groups.items():
        for max_abundance in [0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]:
            for min_residual in [0.0, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4]:
                name = (
                    f"{tier_name}:fit_abundance_fraction<={max_abundance}"
                    f"+fit_residual_fraction>={min_residual}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, max_abundance=max_abundance, min_residual=min_residual: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("fit_abundance_fraction")) <= max_abundance
                        and numeric_or_zero(row.get("fit_residual_fraction")) >= min_residual,
                    )
                )
        for max_score in [250.0, 300.0, 350.0, 400.0]:
            name = f"{tier_name}:score<={max_score}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, max_score=max_score: tier_matches(row, tiers)
                    and numeric_or_zero(row.get("score")) <= max_score,
                )
            )
        for max_pair_rate in [5.0, 10.0, 20.0, 50.0, 100.0]:
            name = f"{tier_name}:pair_consistency_rate<={max_pair_rate}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, max_pair_rate=max_pair_rate: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("pair_consistency_rate")) <= max_pair_rate,
                )
            )
    for patch_class in ["graph_delete", "internal_merge", "junction_delete", "record_delete"]:
        for min_residual in [0.0, 0.1, 0.2, 0.3]:
            name = f"patch_class={patch_class}+fit_residual_fraction>={min_residual}"
            candidates.append(
                (
                    name,
                    lambda row, patch_class=patch_class, min_residual=min_residual: row.get(
                        "patch_class"
                    )
                    == patch_class
                    and numeric_or_zero(row.get("fit_residual_fraction")) >= min_residual,
                )
            )
    return candidates


def filter_summary_fields() -> list[str]:
    return [
        "rank",
        "filter",
        "records",
        "dropped_records",
        "kept_records",
        "uncontained_records",
        "dropped_uncontained_records",
        "uncontained_drop_rate",
        "truth_supported_records",
        "dropped_truth_supported_records",
        "truth_supported_drop_rate",
        "drop_precision",
        "score",
    ]


def tier_matches(row: dict[str, str], tiers: set[str] | None) -> bool:
    return tiers is None or row.get("tier", "") in tiers


def is_uncontained(row: dict[str, str]) -> bool:
    return row.get("truth_status") == "uncontained"


def is_truth_supported(row: dict[str, str]) -> bool:
    status = row.get("truth_status", "")
    return bool(status) and status != "uncontained"


def numeric_or_zero(value: str | None) -> float:
    parsed = numeric(value)
    return parsed if parsed is not None else 0.0


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def flag(value: str | None) -> int:
    return 1 if value in {"1", "true", "True"} else 0


def numeric(value: str | None) -> float | None:
    if value in {None, ""}:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if parsed == parsed else None


def median_numeric(rows: list[dict[str, str]], key: str) -> float:
    values = sorted(value for row in rows if (value := numeric(row.get(key))) is not None)
    if not values:
        return 0.0
    mid = len(values) // 2
    if len(values) % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2.0


def ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
