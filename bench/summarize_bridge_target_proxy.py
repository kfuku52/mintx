#!/usr/bin/env python3
"""Evaluate truth-free bridge-target proxy features against target labels."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i\d+(?:\b|$)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--label-positive-column", default="near_below_target_count")
    parser.add_argument("--candidates", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--rules-out", type=Path)
    parser.add_argument("--pair-rules-out", type=Path)
    parser.add_argument("--ranking-out", type=Path)
    parser.add_argument("--ranking-summary-out", type=Path)
    args = parser.parse_args()

    records = read_fasta(args.assembly)
    labels = read_labels(args.labels, args.label_positive_column)
    candidate_rows = read_tsv(args.candidates) if args.candidates else []
    rows = summarize_features(records, candidate_rows, labels)
    write_tsv(args.out, rows, FEATURE_FIELDS)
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


def summarize_features(
    records: list[dict[str, str]],
    candidate_rows: list[dict[str, str]],
    labels: dict[str, bool],
) -> list[dict[str, str]]:
    records_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in records:
        records_by_gene[record["output_gene"]].append(record)
    candidates_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in candidate_rows:
        candidates_by_gene[row.get("output_gene", "")].append(row)

    rows = []
    for gene in sorted(records_by_gene):
        gene_records = records_by_gene[gene]
        seqs = [record["seq"] for record in gene_records]
        lengths = [len(seq) for seq in seqs]
        pair_overlaps = inter_record_overlaps(seqs)
        candidates = candidates_by_gene.get(gene, [])
        supports = [as_float(row.get("support", "")) for row in candidates]
        min_sides = [
            as_float(row.get("window_flank_min_side_support", ""))
            for row in candidates
        ]
        both_flanks = [
            as_float(row.get("window_both_flank_support", ""))
            for row in candidates
        ]
        rows.append(
            {
                "output_gene": gene,
                "target_gene": bool_text(labels.get(gene, False)),
                "records": str(len(gene_records)),
                "min_record_bases": str(min(lengths) if lengths else 0),
                "max_record_bases": str(max(lengths) if lengths else 0),
                "record_span_bases": str((max(lengths) - min(lengths)) if lengths else 0),
                "short_records_le110": str(sum(1 for length in lengths if length <= 110)),
                "short_records_le120": str(sum(1 for length in lengths if length <= 120)),
                "short_records_le130": str(sum(1 for length in lengths if length <= 130)),
                "long_records_ge250": str(sum(1 for length in lengths if length >= 250)),
                "max_inter_record_terminal_overlap": str(max(pair_overlaps, default=0)),
                "candidate_records": str(len(candidates)),
                "candidate_len47": str(sum(1 for row in candidates if row.get("patch_bases") == "47")),
                "candidate_len48": str(sum(1 for row in candidates if row.get("patch_bases") == "48")),
                "min_candidate_support": fmt(min(supports) if supports else 0.0),
                "max_candidate_support": fmt(max(supports) if supports else 0.0),
                "candidate_support_span": fmt((max(supports) - min(supports)) if supports else 0.0),
                "min_candidate_flank_min_side": fmt(min(min_sides) if min_sides else 0.0),
                "max_candidate_flank_min_side": fmt(max(min_sides) if min_sides else 0.0),
                "min_candidate_both_flank": fmt(min(both_flanks) if both_flanks else 0.0),
                "max_candidate_both_flank": fmt(max(both_flanks) if both_flanks else 0.0),
                "rescued_candidates": str(
                    sum(as_float(row.get("flank_side_support_rescued", "")) > 0 for row in candidates)
                ),
                "record_lengths": ",".join(str(length) for length in sorted(lengths)),
            }
        )
    return rows


def sweep_rules(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    rules = [
        score_rule(rows, rule)
        for rule in candidate_rules(rows)
    ]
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


def score_rankings(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    scorers = [
        (
            "compact_short_candidate",
            [
                ("max_record_bases", False, 2.0),
                ("min_record_bases", False, 1.0),
                ("candidate_support_span", True, 1.0),
                ("max_candidate_support", True, 0.5),
                ("min_candidate_flank_min_side", False, 0.5),
            ],
        ),
        (
            "short_or_candidate_diverse",
            [
                ("min_record_bases", False, 1.0),
                ("max_record_bases", False, 1.0),
                ("candidate_support_span", True, 1.0),
                ("candidate_len47", True, 0.5),
            ],
        ),
        (
            "bridge_need_score_v1",
            [
                ("max_record_bases", False, 1.5),
                ("record_span_bases", False, 0.5),
                ("min_record_bases", False, 0.75),
                ("candidate_support_span", True, 1.0),
                ("max_candidate_both_flank", True, 0.5),
                ("min_candidate_support", False, 0.5),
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
        scored.sort(key=lambda item: (-item[0], item[1]["output_gene"]))
        for rank, (score, row) in enumerate(scored, start=1):
            rows_out.append(
                {
                    "score_name": score_name,
                    "rank": str(rank),
                    "score": fmt(score),
                    "output_gene": row["output_gene"],
                    "target_gene": row["target_gene"],
                    "records": row["records"],
                    "min_record_bases": row["min_record_bases"],
                    "max_record_bases": row["max_record_bases"],
                    "candidate_records": row["candidate_records"],
                    "candidate_support_span": row["candidate_support_span"],
                    "max_candidate_support": row["max_candidate_support"],
                    "min_candidate_flank_min_side": row["min_candidate_flank_min_side"],
                    "max_candidate_both_flank": row["max_candidate_both_flank"],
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
                    "selected_gene_ids": ",".join(row["output_gene"] for row in selected),
                    "selected_target_gene_ids": ",".join(
                        row["output_gene"] for row in selected_positive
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
    field, operator, threshold = rule
    positives = [row for row in rows if row["target_gene"] == "1"]
    selected = [row for row in rows if rule_matches(row, rule)]
    selected_positive = [row for row in selected if row["target_gene"] == "1"]
    precision = ratio(len(selected_positive), len(selected))
    recall = ratio(len(selected_positive), len(positives))
    return {
        "feature": field,
        "operator": operator,
        "threshold": fmt(threshold),
        "selected_genes": str(len(selected)),
        "selected_target_genes": str(len(selected_positive)),
        "all_target_genes": str(len(positives)),
        "precision": fmt(precision),
        "recall": fmt(recall),
        "f1": fmt(ratio(2 * precision * recall, precision + recall)),
        "selected_gene_ids": ",".join(row["output_gene"] for row in selected),
        "selected_target_gene_ids": ",".join(row["output_gene"] for row in selected_positive),
    }


def score_pair_rule(
    rows: list[dict[str, str]],
    left: tuple[str, str, float],
    right: tuple[str, str, float],
) -> dict[str, str]:
    positives = [row for row in rows if row["target_gene"] == "1"]
    selected = [
        row
        for row in rows
        if rule_matches(row, left) and rule_matches(row, right)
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
        "selected_gene_ids": ",".join(row["output_gene"] for row in selected),
        "selected_target_gene_ids": ",".join(row["output_gene"] for row in selected_positive),
    }


def rule_matches(row: dict[str, str], rule: tuple[str, str, float]) -> bool:
    field, operator, threshold = rule
    value = as_float(row.get(field, ""))
    return value >= threshold if operator == ">=" else value <= threshold


def inter_record_overlaps(seqs: list[str]) -> list[int]:
    overlaps = []
    for idx, left in enumerate(seqs):
        for right in seqs[idx + 1 :]:
            overlaps.append(max_terminal_overlap(left, right))
    return overlaps


def max_terminal_overlap(left: str, right: str) -> int:
    best = 0
    limit = min(len(left), len(right))
    for size in range(1, limit + 1):
        if left[-size:] == right[:size]:
            best = max(best, size)
        if right[-size:] == left[:size]:
            best = max(best, size)
    return best


def read_fasta(path: Path) -> list[dict[str, str]]:
    rows = []
    header = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    rows.append(record_from_parts(header, parts))
                header = line[1:].strip()
                parts = []
            else:
                parts.append(line.upper())
    if header is not None:
        rows.append(record_from_parts(header, parts))
    return rows


def record_from_parts(header: str, parts: list[str]) -> dict[str, str]:
    name = header.split()[0]
    match = ID_RE.match(name)
    return {
        "record": name,
        "output_gene": match.group("gene") if match else name,
        "seq": "".join(parts),
    }


def read_labels(path: Path, positive_column: str) -> dict[str, bool]:
    labels = {}
    for row in read_tsv(path):
        gene = row.get("output_gene", "")
        if gene:
            labels[gene] = as_float(row.get(positive_column, "")) > 0.0
    return labels


def read_tsv(path: Path | None) -> list[dict[str, str]]:
    if path is None:
        return []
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


def bool_text(value: bool) -> str:
    return "1" if value else "0"


FEATURE_FIELDS = [
    "output_gene",
    "target_gene",
    "records",
    "min_record_bases",
    "max_record_bases",
    "record_span_bases",
    "short_records_le110",
    "short_records_le120",
    "short_records_le130",
    "long_records_ge250",
    "max_inter_record_terminal_overlap",
    "candidate_records",
    "candidate_len47",
    "candidate_len48",
    "min_candidate_support",
    "max_candidate_support",
    "candidate_support_span",
    "min_candidate_flank_min_side",
    "max_candidate_flank_min_side",
    "min_candidate_both_flank",
    "max_candidate_both_flank",
    "rescued_candidates",
    "record_lengths",
]


NUMERIC_RULE_FIELDS = [
    field
    for field in FEATURE_FIELDS
    if field not in {"output_gene", "target_gene", "record_lengths"}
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
    "output_gene",
    "target_gene",
    "records",
    "min_record_bases",
    "max_record_bases",
    "candidate_records",
    "candidate_support_span",
    "max_candidate_support",
    "min_candidate_flank_min_side",
    "max_candidate_both_flank",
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
