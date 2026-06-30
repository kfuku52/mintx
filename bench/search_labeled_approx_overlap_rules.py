#!/usr/bin/env python3
"""Search simple rules over truth-labeled approximate-overlap candidates."""

from __future__ import annotations

import argparse
import csv
import itertools
import math
import sys
from pathlib import Path


SAFE_CLASSES = {"contained", "kmer_supported_single_group"}
DEFAULT_FEATURES = [
    "overlap",
    "matches",
    "mismatches",
    "identity",
    "alignment_score",
    "cross_pair_support",
    "solid_supported_kmers",
    "solid_total_kmers",
    "solid_fraction",
    "left_source_count",
    "right_source_count",
    "min_source_count",
    "max_source_count",
    "source_count_sum",
    "left_bridge_edges",
    "right_bridge_edges",
    "min_bridge_edges",
    "max_bridge_edges",
    "left_graph_fill_edges",
    "right_graph_fill_edges",
    "max_graph_fill_edges",
    "left_graph_fill_fraction",
    "right_graph_fill_fraction",
    "max_graph_fill_fraction",
    "left_bridge_support_sum",
    "right_bridge_support_sum",
    "min_bridge_support_sum",
    "max_bridge_support_sum",
    "bridge_support_sum_total",
    "left_mean_cov",
    "right_mean_cov",
    "min_mean_cov",
    "max_mean_cov",
    "candidate_len",
]
DOMAIN_THRESHOLDS = {
    "overlap": [4, 6, 10, 15, 19, 20, 29, 30, 60, 80, 120],
    "matches": [4, 6, 10, 15, 20, 30, 60, 80, 120],
    "mismatches": [0, 1, 2, 3, 5, 10],
    "identity": [0.85, 0.88, 0.90, 0.92, 0.95, 0.98, 1.0],
    "alignment_score": [0, 4, 6, 10, 15, 20, 30, 60, 80, 120],
    "cross_pair_support": [0, 1, 2, 3, 5, 10, 20],
    "solid_supported_kmers": [0, 1, 2, 3, 5, 10, 20],
    "solid_total_kmers": [0, 1, 2, 3, 5, 10, 20, 50],
    "solid_fraction": [0.0, 0.10, 0.25, 0.50, 0.75, 1.0],
    "left_source_count": [0, 1, 2, 3, 5, 10],
    "right_source_count": [0, 1, 2, 3, 5, 10],
    "min_source_count": [0, 1, 2, 3, 5, 10],
    "max_source_count": [0, 1, 2, 3, 5, 10],
    "source_count_sum": [0, 1, 2, 3, 5, 10, 20],
    "left_bridge_edges": [0, 1, 2, 3, 5, 10],
    "right_bridge_edges": [0, 1, 2, 3, 5, 10],
    "min_bridge_edges": [0, 1, 2, 3, 5, 10],
    "max_bridge_edges": [0, 1, 2, 3, 5, 10],
    "left_graph_fill_edges": [0, 1, 2, 3, 5, 10],
    "right_graph_fill_edges": [0, 1, 2, 3, 5, 10],
    "max_graph_fill_edges": [0, 1, 2, 3, 5, 10],
    "left_graph_fill_fraction": [0.0, 0.10, 0.25, 0.50, 0.75, 1.0],
    "right_graph_fill_fraction": [0.0, 0.10, 0.25, 0.50, 0.75, 1.0],
    "max_graph_fill_fraction": [0.0, 0.10, 0.25, 0.50, 0.75, 1.0],
    "left_bridge_support_sum": [0, 1, 2, 3, 5, 10, 20, 50],
    "right_bridge_support_sum": [0, 1, 2, 3, 5, 10, 20, 50],
    "min_bridge_support_sum": [0, 1, 2, 3, 5, 10, 20, 50],
    "max_bridge_support_sum": [0, 1, 2, 3, 5, 10, 20, 50],
    "bridge_support_sum_total": [0, 1, 2, 3, 5, 10, 20, 50, 100],
    "candidate_len": [100, 150, 200, 300, 500, 1000],
}


class Predicate:
    def __init__(self, text: str, feature: str, op: str, threshold: float, mask: int):
        self.text = text
        self.feature = feature
        self.op = op
        self.threshold = threshold
        self.mask = mask


class RuleResult:
    def __init__(
        self,
        *,
        rule: str,
        terms: int,
        combinator: str,
        mask: int,
        score: float,
        utility: float,
        rejected: int,
        safe_rejected: int,
        unsafe_rejected: int,
        safe_loss: float,
        unsafe_recall: float,
        reject_precision: float,
        unsafe_minus_safe: int,
    ):
        self.rule = rule
        self.terms = terms
        self.combinator = combinator
        self.mask = mask
        self.score = score
        self.utility = utility
        self.rejected = rejected
        self.safe_rejected = safe_rejected
        self.unsafe_rejected = unsafe_rejected
        self.safe_loss = safe_loss
        self.unsafe_recall = unsafe_recall
        self.reject_precision = reject_precision
        self.unsafe_minus_safe = unsafe_minus_safe


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("tsv", nargs="+", help="truth-labeled candidate TSV file(s)")
    parser.add_argument("--out", help="write rule table here instead of stdout")
    parser.add_argument(
        "--features",
        help="comma-separated numeric feature names; defaults to production-facing fields",
    )
    parser.add_argument(
        "--include-unselected",
        action="store_true",
        help="search over all candidates instead of only selected candidates",
    )
    parser.add_argument("--max-terms", type=int, default=2, choices=[1, 2, 3])
    parser.add_argument(
        "--include-or",
        action="store_true",
        help="also score two-term OR rules; AND rules are always scored",
    )
    parser.add_argument(
        "--three-term-predicate-limit",
        type=int,
        default=96,
        help=(
            "maximum single predicates to expand into three-term AND rules; "
            "keeps explicit three-term searches bounded"
        ),
    )
    parser.add_argument("--top", type=int, default=50, help="number of rules to emit")
    parser.add_argument(
        "--threshold-limit",
        type=int,
        default=48,
        help="maximum observed thresholds per feature before quantile thinning",
    )
    parser.add_argument("--min-rejected", type=int, default=1)
    parser.add_argument("--min-unsafe-recall", type=float, default=0.0)
    parser.add_argument("--max-safe-loss", type=float, default=1.0)
    parser.add_argument(
        "--safe-loss-weight",
        type=float,
        default=1.0,
        help="score = unsafe_recall - safe_loss_weight * safe_loss",
    )
    args = parser.parse_args()
    if args.top <= 0:
        parser.error("--top must be positive")
    if args.threshold_limit <= 0:
        parser.error("--threshold-limit must be positive")
    if args.min_rejected < 0:
        parser.error("--min-rejected must be non-negative")
    if not 0.0 <= args.min_unsafe_recall <= 1.0:
        parser.error("--min-unsafe-recall must be between 0 and 1")
    if not 0.0 <= args.max_safe_loss <= 1.0:
        parser.error("--max-safe-loss must be between 0 and 1")
    if args.safe_loss_weight < 0.0:
        parser.error("--safe-loss-weight must be non-negative")
    if args.three_term_predicate_limit <= 0:
        parser.error("--three-term-predicate-limit must be positive")

    rows = []
    for path_text in args.tsv:
        rows.extend(read_rows(Path(path_text)))
    if not args.include_unselected:
        rows = [row for row in rows if parse_bool(row.get("selected", ""))]
    features = parse_features(args.features)
    results = search_rules(
        rows,
        features=features,
        max_terms=args.max_terms,
        include_or=args.include_or,
        threshold_limit=args.threshold_limit,
        min_rejected=args.min_rejected,
        min_unsafe_recall=args.min_unsafe_recall,
        max_safe_loss=args.max_safe_loss,
        safe_loss_weight=args.safe_loss_weight,
        three_term_predicate_limit=args.three_term_predicate_limit,
    )
    results = results[: args.top]

    handle = open(args.out, "w", newline="") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields(),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for result in results:
            writer.writerow(format_result(result, rows))
    finally:
        if args.out:
            handle.close()
    return 0


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_features(features: str | None) -> list[str]:
    if not features:
        return list(DEFAULT_FEATURES)
    parsed = [feature.strip() for feature in features.split(",") if feature.strip()]
    return parsed or list(DEFAULT_FEATURES)


def search_rules(
    rows: list[dict[str, str]],
    *,
    features: list[str],
    max_terms: int,
    include_or: bool,
    threshold_limit: int,
    min_rejected: int,
    min_unsafe_recall: float,
    max_safe_loss: float,
    safe_loss_weight: float,
    three_term_predicate_limit: int = 96,
) -> list[RuleResult]:
    augmented = [augment_row(row) for row in rows]
    safe_mask = bitmask(i for i, row in enumerate(rows) if is_safe(row))
    all_mask = (1 << len(rows)) - 1
    unsafe_mask = all_mask & ~safe_mask
    predicates = build_predicates(augmented, features, threshold_limit)
    results = []
    seen_masks: set[int] = set()

    for predicate in predicates:
        add_rule_result(
            results,
            seen_masks,
            predicate.text,
            1,
            "single",
            predicate.mask,
            all_mask,
            safe_mask,
            unsafe_mask,
            min_rejected,
            min_unsafe_recall,
            max_safe_loss,
            safe_loss_weight,
        )

    if max_terms >= 2:
        for left, right in itertools.combinations(predicates, 2):
            if left.feature == right.feature:
                continue
            add_rule_result(
                results,
                seen_masks,
                f"({left.text}) AND ({right.text})",
                2,
                "and",
                left.mask & right.mask,
                all_mask,
                safe_mask,
                unsafe_mask,
                min_rejected,
                min_unsafe_recall,
                max_safe_loss,
                safe_loss_weight,
            )
            if include_or:
                add_rule_result(
                    results,
                    seen_masks,
                    f"({left.text}) OR ({right.text})",
                    2,
                    "or",
                    left.mask | right.mask,
                    all_mask,
                    safe_mask,
                    unsafe_mask,
                    min_rejected,
                    min_unsafe_recall,
                    max_safe_loss,
                    safe_loss_weight,
                )

    if max_terms >= 3:
        expansion_predicates = ranked_predicates_for_expansion(
            predicates,
            safe_mask,
            unsafe_mask,
            three_term_predicate_limit,
        )
        for first, second, third in itertools.combinations(expansion_predicates, 3):
            if len({first.feature, second.feature, third.feature}) < 3:
                continue
            add_rule_result(
                results,
                seen_masks,
                f"({first.text}) AND ({second.text}) AND ({third.text})",
                3,
                "and",
                first.mask & second.mask & third.mask,
                all_mask,
                safe_mask,
                unsafe_mask,
                min_rejected,
                min_unsafe_recall,
                max_safe_loss,
                safe_loss_weight,
            )

    results.sort(key=sort_key)
    return results


def augment_row(row: dict[str, str]) -> dict[str, float]:
    values = {key: parse_float_optional(value) for key, value in row.items()}
    add_pair(values, "source_count", "left_source_count", "right_source_count")
    add_pair(values, "bridge_edges", "left_bridge_edges", "right_bridge_edges")
    add_pair(values, "graph_fill_edges", "left_graph_fill_edges", "right_graph_fill_edges")
    add_pair(
        values,
        "graph_fill_fraction",
        "left_graph_fill_fraction",
        "right_graph_fill_fraction",
    )
    add_pair(
        values,
        "bridge_support_sum",
        "left_bridge_support_sum",
        "right_bridge_support_sum",
    )
    if (
        values.get("bridge_support_sum_total") is None
        and values.get("source_bridge_support_sum_total") is not None
    ):
        values["bridge_support_sum_total"] = values["source_bridge_support_sum_total"]
    if (
        values.get("source_bridge_support_sum_total") is None
        and values.get("bridge_support_sum_total") is not None
    ):
        values["source_bridge_support_sum_total"] = values["bridge_support_sum_total"]
    add_pair(values, "mean_cov", "left_mean_cov", "right_mean_cov")
    if values.get("candidate_len") is None:
        left_len = values.get("left_len")
        right_len = values.get("right_len")
        overlap = values.get("overlap")
        if left_len is not None and right_len is not None and overlap is not None:
            values["candidate_len"] = left_len + right_len - overlap
    return {key: value for key, value in values.items() if value is not None}


def add_pair(values: dict[str, float | None], name: str, left: str, right: str) -> None:
    left_value = values.get(left)
    right_value = values.get(right)
    if left_value is None or right_value is None:
        return
    values[f"min_{name}"] = min(left_value, right_value)
    values[f"max_{name}"] = max(left_value, right_value)
    values[f"{name}_total"] = left_value + right_value
    if name.endswith("_count"):
        values[f"{name}_sum"] = left_value + right_value


def build_predicates(
    rows: list[dict[str, float]], features: list[str], threshold_limit: int
) -> list[Predicate]:
    predicates = []
    seen = set()
    for feature in features:
        values = [row[feature] for row in rows if feature in row and is_finite(row[feature])]
        if not values:
            continue
        thresholds = candidate_thresholds(feature, values, threshold_limit)
        for threshold in thresholds:
            for op in ["<=", ">="]:
                text = f"{feature} {op} {format_float(threshold)}"
                key = (feature, op, threshold)
                if key in seen:
                    continue
                seen.add(key)
                mask = predicate_mask(rows, feature, op, threshold)
                if mask == 0:
                    continue
                predicates.append(Predicate(text, feature, op, threshold, mask))
    return predicates


def candidate_thresholds(feature: str, values: list[float], threshold_limit: int) -> list[float]:
    observed = sorted(set(values))
    if len(observed) > threshold_limit:
        observed = thin_values(observed, threshold_limit)
    thresholds = set(observed)
    for value in DOMAIN_THRESHOLDS.get(feature, []):
        if min(values) <= value <= max(values):
            thresholds.add(float(value))
    return sorted(thresholds)


def thin_values(values: list[float], limit: int) -> list[float]:
    if len(values) <= limit:
        return values
    if limit == 1:
        return [values[len(values) // 2]]
    thinned = []
    for index in range(limit):
        pos = round(index * (len(values) - 1) / (limit - 1))
        thinned.append(values[pos])
    return sorted(set(thinned))


def predicate_mask(
    rows: list[dict[str, float]], feature: str, op: str, threshold: float
) -> int:
    matched = []
    for index, row in enumerate(rows):
        value = row.get(feature)
        if value is None:
            continue
        if op == "<=" and value <= threshold:
            matched.append(index)
        elif op == ">=" and value >= threshold:
            matched.append(index)
    return bitmask(matched)


def ranked_predicates_for_expansion(
    predicates: list[Predicate],
    safe_mask: int,
    unsafe_mask: int,
    limit: int,
) -> list[Predicate]:
    ranked = sorted(
        predicates,
        key=lambda predicate: predicate_expansion_sort_key(predicate, safe_mask, unsafe_mask),
    )
    return ranked[:limit]


def predicate_expansion_sort_key(
    predicate: Predicate,
    safe_mask: int,
    unsafe_mask: int,
) -> tuple[float, int, int, str]:
    safe_rejected = popcount(predicate.mask & safe_mask)
    unsafe_rejected = popcount(predicate.mask & unsafe_mask)
    total_safe = popcount(safe_mask)
    total_unsafe = popcount(unsafe_mask)
    score = ratio(unsafe_rejected, total_unsafe) - ratio(safe_rejected, total_safe)
    return (-score, -unsafe_rejected, safe_rejected, predicate.text)


def add_rule_result(
    results: list[RuleResult],
    seen_masks: set[int],
    rule: str,
    terms: int,
    combinator: str,
    mask: int,
    all_mask: int,
    safe_mask: int,
    unsafe_mask: int,
    min_rejected: int,
    min_unsafe_recall: float,
    max_safe_loss: float,
    safe_loss_weight: float,
) -> None:
    if mask == 0 or mask == all_mask or mask in seen_masks:
        return
    seen_masks.add(mask)
    rejected = popcount(mask)
    if rejected < min_rejected:
        return
    safe_rejected = popcount(mask & safe_mask)
    unsafe_rejected = popcount(mask & unsafe_mask)
    total_safe = popcount(safe_mask)
    total_unsafe = popcount(unsafe_mask)
    safe_loss = ratio(safe_rejected, total_safe)
    unsafe_recall = ratio(unsafe_rejected, total_unsafe)
    if unsafe_recall < min_unsafe_recall or safe_loss > max_safe_loss:
        return
    score = unsafe_recall - safe_loss_weight * safe_loss
    utility = unsafe_rejected - safe_loss_weight * safe_rejected
    results.append(
        RuleResult(
            rule=rule,
            terms=terms,
            combinator=combinator,
            mask=mask,
            score=score,
            utility=utility,
            rejected=rejected,
            safe_rejected=safe_rejected,
            unsafe_rejected=unsafe_rejected,
            safe_loss=safe_loss,
            unsafe_recall=unsafe_recall,
            reject_precision=ratio(unsafe_rejected, rejected),
            unsafe_minus_safe=unsafe_rejected - safe_rejected,
        )
    )


def sort_key(result: RuleResult) -> tuple[float, float, int, int, int, str]:
    return (
        -result.score,
        -result.utility,
        -result.unsafe_rejected,
        result.safe_rejected,
        result.terms,
        result.rule,
    )


def output_fields() -> list[str]:
    return [
        "rule",
        "terms",
        "combinator",
        "selected",
        "selected_safe",
        "selected_unsafe",
        "selected_rejected",
        "selected_safe_rejected",
        "selected_unsafe_rejected",
        "selected_safe_loss",
        "selected_unsafe_recall",
        "selected_reject_precision",
        "selected_unsafe_minus_safe",
        "score",
        "utility",
    ]


def format_result(result: RuleResult, rows: list[dict[str, str]]) -> dict[str, str]:
    total_safe = sum(1 for row in rows if is_safe(row))
    total_unsafe = len(rows) - total_safe
    return {
        "rule": result.rule,
        "terms": str(result.terms),
        "combinator": result.combinator,
        "selected": str(len(rows)),
        "selected_safe": str(total_safe),
        "selected_unsafe": str(total_unsafe),
        "selected_rejected": str(result.rejected),
        "selected_safe_rejected": str(result.safe_rejected),
        "selected_unsafe_rejected": str(result.unsafe_rejected),
        "selected_safe_loss": format_float(result.safe_loss),
        "selected_unsafe_recall": format_float(result.unsafe_recall),
        "selected_reject_precision": format_float(result.reject_precision),
        "selected_unsafe_minus_safe": str(result.unsafe_minus_safe),
        "score": format_float(result.score),
        "utility": format_float(result.utility),
    }


def bitmask(indices: object) -> int:
    mask = 0
    for index in indices:
        mask |= 1 << int(index)
    return mask


def popcount(mask: int) -> int:
    return bin(mask).count("1")


def is_safe(row: dict[str, str]) -> bool:
    safe = row.get("candidate_truth_safe", "")
    if safe:
        return parse_bool(safe)
    return row.get("candidate_truth_class", "") in SAFE_CLASSES


def parse_bool(value: str) -> bool:
    return value.lower() in {"1", "true", "yes"}


def parse_float_optional(value: object) -> float | None:
    if value is None or value == "":
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if is_finite(parsed) else None


def is_finite(value: float) -> bool:
    return math.isfinite(value)


def ratio(numerator: int | float, denominator: int | float) -> float:
    return numerator / denominator if denominator else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
