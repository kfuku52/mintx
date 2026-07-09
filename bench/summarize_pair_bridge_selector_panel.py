#!/usr/bin/env python3
"""Evaluate pair-bridge selector features across multiple seed panels."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--features",
        action="append",
        required=True,
        help="DATASET=path to pair bridge per-gene TSV",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--rules-out", type=Path)
    parser.add_argument("--pair-rules-out", type=Path)
    parser.add_argument("--ranking-out", type=Path)
    parser.add_argument("--ranking-summary-out", type=Path)
    args = parser.parse_args()

    rows = read_feature_inputs(args.features)
    write_tsv(args.out, rows, PANEL_FIELDS)
    print(args.out)
    if args.rules_out:
        rules = sweep_rules(rows)
        write_tsv(args.rules_out, rules, RULE_FIELDS)
        print(args.rules_out)
    if args.pair_rules_out:
        pair_rules = sweep_pair_rules(rows)
        write_tsv(args.pair_rules_out, pair_rules, PAIR_RULE_FIELDS)
        print(args.pair_rules_out)
    if args.ranking_out:
        ranking_rows = score_rankings(rows)
        write_tsv(args.ranking_out, ranking_rows, RANKING_FIELDS)
        print(args.ranking_out)
        if args.ranking_summary_out:
            summary_rows = summarize_ranking_rows(ranking_rows)
            write_tsv(args.ranking_summary_out, summary_rows, RANKING_SUMMARY_FIELDS)
            print(args.ranking_summary_out)
    return 0


def read_feature_inputs(inputs: list[str]) -> list[dict[str, str]]:
    rows = []
    for item in inputs:
        if "=" not in item:
            raise SystemExit(f"--features must be DATASET=path, got: {item}")
        dataset, path_text = item.split("=", 1)
        if not dataset:
            raise SystemExit(f"empty dataset label in --features: {item}")
        for row in read_tsv(Path(path_text)):
            panel_row = {"dataset": dataset, **row}
            panel_row["panel_gene_id"] = f"{dataset}:{row.get('output_gene', '')}"
            rows.append(panel_row)
    return rows


def sweep_rules(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    rules = [score_rule(rows, rule) for rule in candidate_rules(rows)]
    rules.sort(
        key=lambda row: (
            -as_float(row["f1"]),
            -as_float(row["precision"]),
            -as_float(row["recall"]),
            row["feature"],
            row["operator"],
            as_float(row["threshold"]),
        )
    )
    return rules


def sweep_pair_rules(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    rules = candidate_rules(rows)
    pair_rows = []
    for left_idx, left in enumerate(rules):
        for right in rules[left_idx + 1 :]:
            pair_rows.append(score_pair_rule(rows, left, right))
    pair_rows.sort(
        key=lambda row: (
            -as_float(row["f1"]),
            -as_float(row["precision"]),
            -as_float(row["recall"]),
            row["left_feature"],
            row["left_operator"],
            as_float(row["left_threshold"]),
            row["right_feature"],
            row["right_operator"],
            as_float(row["right_threshold"]),
        )
    )
    return pair_rows


def candidate_rules(rows: list[dict[str, str]]) -> list[tuple[str, str, float]]:
    rules = []
    for field in NUMERIC_RULE_FIELDS:
        values = sorted({as_float(row.get(field, "")) for row in rows})
        for threshold in values:
            rules.append((field, ">=", threshold))
            rules.append((field, "<=", threshold))
    return rules


def score_rule(
    rows: list[dict[str, str]],
    rule: tuple[str, str, float],
) -> dict[str, str]:
    positives = [row for row in rows if row["target_gene"] == "1"]
    selected = [row for row in rows if rule_matches(row, rule)]
    selected_positive = [row for row in selected if row["target_gene"] == "1"]
    precision = ratio(len(selected_positive), len(selected))
    recall = ratio(len(selected_positive), len(positives))
    return {
        "feature": rule[0],
        "operator": rule[1],
        "threshold": fmt(rule[2]),
        "selected_genes": str(len(selected)),
        "selected_target_genes": str(len(selected_positive)),
        "all_target_genes": str(len(positives)),
        "precision": fmt(precision),
        "recall": fmt(recall),
        "f1": fmt(ratio(2 * precision * recall, precision + recall)),
        "selected_gene_ids": ",".join(row["panel_gene_id"] for row in selected),
        "selected_target_gene_ids": ",".join(
            row["panel_gene_id"] for row in selected_positive
        ),
    }


def score_pair_rule(
    rows: list[dict[str, str]],
    left: tuple[str, str, float],
    right: tuple[str, str, float],
) -> dict[str, str]:
    positives = [row for row in rows if row["target_gene"] == "1"]
    selected = [
        row for row in rows if rule_matches(row, left) and rule_matches(row, right)
    ]
    selected_positive = [row for row in selected if row["target_gene"] == "1"]
    precision = ratio(len(selected_positive), len(selected))
    recall = ratio(len(selected_positive), len(positives))
    return {
        "left_feature": left[0],
        "left_operator": left[1],
        "left_threshold": fmt(left[2]),
        "right_feature": right[0],
        "right_operator": right[1],
        "right_threshold": fmt(right[2]),
        "selected_genes": str(len(selected)),
        "selected_target_genes": str(len(selected_positive)),
        "all_target_genes": str(len(positives)),
        "precision": fmt(precision),
        "recall": fmt(recall),
        "f1": fmt(ratio(2 * precision * recall, precision + recall)),
        "selected_gene_ids": ",".join(row["panel_gene_id"] for row in selected),
        "selected_target_gene_ids": ",".join(
            row["panel_gene_id"] for row in selected_positive
        ),
    }


def rule_matches(row: dict[str, str], rule: tuple[str, str, float]) -> bool:
    field, operator, threshold = rule
    value = as_float(row.get(field, ""))
    return value >= threshold if operator == ">=" else value <= threshold


def score_rankings(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    scorers = [
        (
            "coverage_divergent_pair_bridge_score_v2",
            [
                ("pair_bridge_score", True, 1.0),
                ("max_pair_coverage_ratio", True, 0.75),
                ("max_pair_mean_read_pair_ambiguity", False, 0.25),
            ],
        ),
        (
            "terminal_divergent_compact_score_v1",
            [
                ("pair_bridge_score", True, 1.0),
                ("max_pair_coverage_ratio", True, 0.75),
                ("terminal_anchor_bases", True, 0.25),
                ("max_record_bases", False, 0.25),
            ],
        ),
        (
            "coverage_divergent_effective_score_v1",
            [
                ("effective_pair_bridge_score", True, 1.0),
                ("max_pair_coverage_ratio", True, 0.75),
                ("max_pair_mean_read_pair_ambiguity", False, 0.25),
            ],
        ),
    ]
    rows_out = []
    for score_name, terms in scorers:
        scored = []
        for row in rows:
            score = sum(
                percentile_score(rows, row, field, high_is_good) * weight
                for field, high_is_good, weight in terms
            )
            scored.append((score, row))
        scored.sort(key=lambda item: (-item[0], item[1]["panel_gene_id"]))
        for rank, (score, row) in enumerate(scored, start=1):
            rows_out.append(
                {
                    "score_name": score_name,
                    "rank": str(rank),
                    "score": fmt(score),
                    "dataset": row["dataset"],
                    "output_gene": row["output_gene"],
                    "panel_gene_id": row["panel_gene_id"],
                    "target_gene": row["target_gene"],
                    "selected_bridge_pairs": row["selected_bridge_pairs"],
                    "terminal_anchor_bases": row["terminal_anchor_bases"],
                    "max_pair_coverage_ratio": row["max_pair_coverage_ratio"],
                    "max_pair_mean_read_pair_ambiguity": row[
                        "max_pair_mean_read_pair_ambiguity"
                    ],
                    "pair_bridge_score": row["pair_bridge_score"],
                    "effective_pair_bridge_score": row["effective_pair_bridge_score"],
                    "max_record_bases": row["max_record_bases"],
                }
            )
    return rows_out


def summarize_ranking_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_score: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_score[row["score_name"]].append(row)
    summary = []
    for score_name, score_rows in sorted(by_score.items()):
        score_rows = sorted(score_rows, key=lambda row: as_float(row["rank"]))
        positives = [row for row in score_rows if row["target_gene"] == "1"]
        for k in range(1, len(score_rows) + 1):
            selected = score_rows[:k]
            selected_positive = [row for row in selected if row["target_gene"] == "1"]
            precision = ratio(len(selected_positive), len(selected))
            recall = ratio(len(selected_positive), len(positives))
            summary.append(
                {
                    "score_name": score_name,
                    "top_k": str(k),
                    "selected_target_genes": str(len(selected_positive)),
                    "all_target_genes": str(len(positives)),
                    "precision": fmt(precision),
                    "recall": fmt(recall),
                    "f1": fmt(ratio(2 * precision * recall, precision + recall)),
                    "selected_gene_ids": ",".join(
                        row["panel_gene_id"] for row in selected
                    ),
                    "selected_target_gene_ids": ",".join(
                        row["panel_gene_id"] for row in selected_positive
                    ),
                }
            )
    summary.sort(
        key=lambda row: (
            -as_float(row["f1"]),
            -as_float(row["precision"]),
            -as_float(row["recall"]),
            row["score_name"],
            as_float(row["top_k"]),
        )
    )
    return summary


def percentile_score(
    rows: list[dict[str, str]],
    row: dict[str, str],
    field: str,
    high_is_good: bool,
) -> float:
    values = sorted(as_float(item.get(field, "")) for item in rows)
    if len(values) <= 1:
        return 0.0
    value = as_float(row.get(field, ""))
    rank = sum(1 for item in values if item <= value) - 1
    percentile = rank / (len(values) - 1)
    return percentile if high_is_good else 1.0 - percentile


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def ratio(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


PANEL_FIELDS = [
    "dataset",
    "panel_gene_id",
    "output_gene",
    "target_gene",
    "records",
    "record_pairs",
    "observed_bridge_pairs",
    "selected_bridge_pairs",
    "effective_selected_bridge_pairs",
    "terminal_anchor_bases",
    "max_pair_support_reads",
    "max_pair_effective_support_reads",
    "max_pair_mean_read_pair_ambiguity",
    "max_pair_novel_run_kmers",
    "max_pair_unique_novel_fraction",
    "min_pair_coverage_ratio",
    "max_pair_coverage_ratio",
    "min_pair_length_ratio",
    "pair_bridge_score",
    "effective_pair_bridge_score",
    "min_record_bases",
    "max_record_bases",
    "record_lengths",
]


NUMERIC_RULE_FIELDS = [
    field
    for field in PANEL_FIELDS
    if field not in {"dataset", "panel_gene_id", "output_gene", "target_gene", "record_lengths"}
]


RULE_FIELDS = [
    "feature",
    "operator",
    "threshold",
    "selected_genes",
    "selected_target_genes",
    "all_target_genes",
    "precision",
    "recall",
    "f1",
    "selected_gene_ids",
    "selected_target_gene_ids",
]


PAIR_RULE_FIELDS = [
    "left_feature",
    "left_operator",
    "left_threshold",
    "right_feature",
    "right_operator",
    "right_threshold",
    "selected_genes",
    "selected_target_genes",
    "all_target_genes",
    "precision",
    "recall",
    "f1",
    "selected_gene_ids",
    "selected_target_gene_ids",
]


RANKING_FIELDS = [
    "score_name",
    "rank",
    "score",
    "dataset",
    "output_gene",
    "panel_gene_id",
    "target_gene",
    "selected_bridge_pairs",
    "terminal_anchor_bases",
    "max_pair_coverage_ratio",
    "max_pair_mean_read_pair_ambiguity",
    "pair_bridge_score",
    "effective_pair_bridge_score",
    "max_record_bases",
]


RANKING_SUMMARY_FIELDS = [
    "score_name",
    "top_k",
    "selected_target_genes",
    "all_target_genes",
    "precision",
    "recall",
    "f1",
    "selected_gene_ids",
    "selected_target_gene_ids",
]


if __name__ == "__main__":
    raise SystemExit(main())
