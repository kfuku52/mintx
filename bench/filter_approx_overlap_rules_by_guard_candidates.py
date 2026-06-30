#!/usr/bin/env python3
"""Annotate mined approximate-overlap rules with unlabeled guard-set rejection."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import search_labeled_approx_overlap_rules as rule_search


TERM_RE = re.compile(r"^\(?([A-Za-z0-9_]+)\s+(<=|>=)\s+([-+0-9.eE]+)\)?$")


class RuleTerm:
    def __init__(self, feature: str, op: str, threshold: float):
        self.feature = feature
        self.op = op
        self.threshold = threshold

    def matches(self, row: dict[str, float]) -> bool:
        value = row.get(self.feature)
        if value is None:
            return False
        if self.op == "<=":
            return value <= self.threshold
        if self.op == ">=":
            return value >= self.threshold
        raise ValueError(f"unsupported operator: {self.op}")


class ParsedRule:
    def __init__(self, combinator: str, terms: list[RuleTerm]):
        self.combinator = combinator
        self.terms = terms

    def matches(self, row: dict[str, float]) -> bool:
        if self.combinator == "single" or self.combinator == "and":
            return all(term.matches(row) for term in self.terms)
        if self.combinator == "or":
            return any(term.matches(row) for term in self.terms)
        raise ValueError(f"unsupported combinator: {self.combinator}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rules", required=True, help="rule TSV from search_labeled_approx_overlap_rules.py")
    parser.add_argument(
        "--guard-candidates",
        nargs="+",
        required=True,
        help="unlabeled or labeled approximate-overlap candidate TSV(s)",
    )
    parser.add_argument("--out", help="write annotated rule TSV here instead of stdout")
    parser.add_argument(
        "--include-unselected",
        action="store_true",
        help="evaluate all guard rows instead of selected guard candidates only",
    )
    args = parser.parse_args()

    rules = read_tsv(Path(args.rules))
    guard_rows = []
    for path_text in args.guard_candidates:
        guard_rows.extend(read_tsv(Path(path_text)))
    if not args.include_unselected:
        guard_rows = [
            row for row in guard_rows if rule_search.parse_bool(row.get("selected", ""))
        ]
    augmented_guard_rows = [rule_search.augment_row(row) for row in guard_rows]

    output_rows = []
    for row in rules:
        parsed = parse_rule(row.get("rule", ""), row.get("combinator", ""))
        rejected = sum(1 for guard in augmented_guard_rows if parsed.matches(guard))
        annotated = dict(row)
        annotated["guard_selected"] = str(len(augmented_guard_rows))
        annotated["guard_rejected"] = str(rejected)
        annotated["guard_rejected_fraction"] = rule_search.format_float(
            rule_search.ratio(rejected, len(augmented_guard_rows))
        )
        output_rows.append(annotated)

    fields = list(rules[0].keys()) if rules else []
    for field in ["guard_selected", "guard_rejected", "guard_rejected_fraction"]:
        if field not in fields:
            fields.append(field)

    handle = open(args.out, "w", newline="") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output_rows)
    finally:
        if args.out:
            handle.close()
    return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_rule(rule: str, combinator: str) -> ParsedRule:
    if not rule:
        raise ValueError("empty rule")
    combinator = combinator or "single"
    if combinator == "single":
        terms = [parse_term(rule)]
    elif combinator == "and":
        terms = [parse_term(part) for part in rule.split(" AND ")]
    elif combinator == "or":
        terms = [parse_term(part) for part in rule.split(" OR ")]
    else:
        raise ValueError(f"unsupported combinator: {combinator}")
    return ParsedRule(combinator, terms)


def parse_term(text: str) -> RuleTerm:
    text = text.strip()
    match = TERM_RE.match(text)
    if not match:
        raise ValueError(f"cannot parse rule term: {text}")
    feature, op, threshold = match.groups()
    return RuleTerm(feature, op, float(threshold))


if __name__ == "__main__":
    raise SystemExit(main())
