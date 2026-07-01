#!/usr/bin/env python3
"""Write a replay-ready post-read-terminal prefix-graft compare variant plan."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
from pathlib import Path


FIELDS = [
    "group",
    "summary_filter_args",
    "next_recommendation_stage",
    "summary_filter_group_next_stage",
    "summary_filter_group_paths",
    "summary_filter_group_replay_phase",
    "summary_filter_group_replay_order",
    "compare_variant",
    "compare_arg",
    "compare_variant_arg",
    "required_report_sum",
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "recommended",
    "post_prefix_graft_min_anchor_bases",
    "post_prefix_graft_min_added_bases",
    "post_prefix_graft_max_patches",
    "post_prefix_graft_min_replaced_sources",
    "post_prefix_graft_min_contained_records",
]

DEFAULT_BASE_COMPARE_ARG = (
    "--mintx-component-read-terminal-extend-preset "
    "degraded-prefix1-longest-terminal-contained-source"
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--recommendation-in",
        type=Path,
        help=(
            "optional partial-completion recommendation TSV; writes one plan row "
            "per recommended row and carries its summary/backlog gates"
        ),
    )
    parser.add_argument(
        "--recommendation-next-stage",
        action="append",
        default=[],
        help=(
            "optional next_recommendation_stage filter for --recommendation-in; "
            "rows without stage metadata remain eligible"
        ),
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="fail when --recommendation-in has no recommended rows",
    )
    parser.add_argument(
        "--base-compare-arg",
        default=DEFAULT_BASE_COMPARE_ARG,
        help=(
            "bench/compare.py arguments for the read-terminal variant that the "
            "post-prefix graft probe should build on"
        ),
    )
    parser.add_argument("--compare-variant", default="")
    parser.add_argument("--min-anchor-bases", type=int, default=80)
    parser.add_argument("--min-added-bases", type=int, default=80)
    parser.add_argument("--max-patches", type=int, default=8)
    parser.add_argument("--min-replaced-sources", type=int, default=2)
    parser.add_argument("--min-contained-records", type=int, default=3)
    parser.add_argument(
        "--required-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help=(
            "explicit required_report_sum value; defaults to the strongest "
            "post-prefix activity counter implied by the gates"
        ),
    )
    parser.add_argument(
        "--no-default-required-report-sum",
        action="store_true",
        help="only emit explicitly supplied --required-report-sum values",
    )
    parser.add_argument("--required-eval-sum-delta", action="append", default=[])
    parser.add_argument("--candidate-delta-gate", action="append", default=[])
    parser.add_argument("--required-summary-sum-delta", action="append", default=[])
    args = parser.parse_args()

    validate_args(parser, args)
    write_plan(args.out, plan_rows(args, parser))
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if not args.base_compare_arg.strip():
        parser.error("--base-compare-arg must not be empty")
    for name in [
        "min_anchor_bases",
        "min_added_bases",
        "max_patches",
        "min_replaced_sources",
        "min_contained_records",
    ]:
        value = getattr(args, name)
        if value < 0:
            parser.error(f"--{name.replace('_', '-')} must be nonnegative")
    if args.min_anchor_bases == 0:
        parser.error("--min-anchor-bases must be positive")
    if args.min_added_bases == 0:
        parser.error("--min-added-bases must be positive")
    if args.max_patches == 0:
        parser.error("--max-patches must be positive")
    if args.min_replaced_sources > 2:
        parser.error("--min-replaced-sources must be in 0..=2")


def plan_rows(
    args: argparse.Namespace,
    parser: argparse.ArgumentParser,
) -> list[dict[str, str]]:
    if not args.recommendation_in:
        return [plan_row(args)]
    recommendation_rows = recommended_rows(
        args.recommendation_in,
        set(args.recommendation_next_stage),
    )
    if args.require_recommendation and not recommendation_rows:
        parser.error(
            f"no recommended rows in --recommendation-in: {args.recommendation_in}"
        )
    return [
        plan_row(args, row, recommendation_path=args.recommendation_in)
        for row in recommendation_rows
    ]


def plan_row(
    args: argparse.Namespace,
    recommendation: dict[str, str] | None = None,
    recommendation_path: Path | None = None,
) -> dict[str, str]:
    compare_variant = compare_variant_label(args, recommendation)
    compare_arg = " ".join(
        [
            args.base_compare_arg.strip(),
            "--mintx-component-read-terminal-post-prefix-graft-min-anchor-bases",
            str(args.min_anchor_bases),
            "--mintx-component-read-terminal-post-prefix-graft-min-added-bases",
            str(args.min_added_bases),
            "--mintx-component-read-terminal-post-prefix-graft-max-patches",
            str(args.max_patches),
            "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources",
            str(args.min_replaced_sources),
            "--mintx-component-read-terminal-post-prefix-graft-min-contained-records",
            str(args.min_contained_records),
        ]
    )
    required_report_sum = required_report_sums(args, recommendation)
    return {
        "group": recommendation_value(recommendation, "group"),
        "summary_filter_args": recommendation_value(recommendation, "summary_filter_args"),
        "next_recommendation_stage": recommendation_value(
            recommendation,
            "next_recommendation_stage",
        ),
        "summary_filter_group_next_stage": recommendation_metadata_value(
            recommendation,
            "summary_filter_group_next_stage",
            "next_recommendation_stage",
        ),
        "summary_filter_group_paths": recommendation_source_paths(
            recommendation,
            recommendation_path,
        ),
        "summary_filter_group_replay_phase": recommendation_metadata_value(
            recommendation,
            "next_replay_phase",
            "summary_filter_group_replay_phase",
        ),
        "summary_filter_group_replay_order": recommendation_metadata_value(
            recommendation,
            "next_replay_order",
            "summary_filter_group_replay_order",
        ),
        "compare_variant": compare_variant,
        "compare_arg": compare_arg,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "required_report_sum": ";".join(required_report_sum),
        "required_eval_sum_delta": ";".join(
            joined_requirement_values(
                recommendation,
                "required_eval_sum_delta",
                args.required_eval_sum_delta,
            )
        ),
        "candidate_delta_gate": ";".join(
            joined_requirement_values(
                recommendation,
                "candidate_delta_gate",
                args.candidate_delta_gate,
            )
        ),
        "required_summary_sum_delta": ";".join(
            joined_requirement_values(
                recommendation,
                "required_summary_sum_delta",
                args.required_summary_sum_delta,
            )
        ),
        "recommended": "true",
        "post_prefix_graft_min_anchor_bases": str(args.min_anchor_bases),
        "post_prefix_graft_min_added_bases": str(args.min_added_bases),
        "post_prefix_graft_max_patches": str(args.max_patches),
        "post_prefix_graft_min_replaced_sources": str(args.min_replaced_sources),
        "post_prefix_graft_min_contained_records": str(args.min_contained_records),
    }


def compare_variant_label(
    args: argparse.Namespace,
    recommendation: dict[str, str] | None,
) -> str:
    base = args.compare_variant or default_compare_variant(args)
    if recommendation is None:
        return base
    group = safe_label(recommendation.get("group", ""))
    if not group:
        return base
    return safe_label(f"{base}_{group}")


def default_compare_variant(args: argparse.Namespace) -> str:
    return safe_label(
        "postprefix"
        f"_a{args.min_anchor_bases}"
        f"_add{args.min_added_bases}"
        f"_max{args.max_patches}"
        f"_r{args.min_replaced_sources}"
        f"_c{args.min_contained_records}"
    )


def safe_label(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def required_report_sums(
    args: argparse.Namespace,
    recommendation: dict[str, str] | None,
) -> list[str]:
    values = joined_requirement_values(
        recommendation,
        "required_report_sum",
        args.required_report_sum,
    )
    if args.no_default_required_report_sum:
        return values
    if args.min_contained_records > 0:
        values.append(
            "component_path_read_terminal_post_prefix_graft_contained_source_records"
            f">={args.min_contained_records}"
        )
    elif args.min_replaced_sources > 0:
        values.append(
            "component_path_read_terminal_post_prefix_graft_replaced_source_records"
            f">={args.min_replaced_sources}"
        )
    else:
        values.append("component_path_read_terminal_post_prefix_graft_patch_paths>=1")
    return dedupe_preserve_order(values)


def joined_requirement_values(
    row: dict[str, str] | None,
    field: str,
    explicit_values: list[str],
) -> list[str]:
    values = []
    values.extend(split_required_values(recommendation_value(row, field)))
    values.extend(explicit_values)
    return dedupe_preserve_order(values)


def recommendation_value(row: dict[str, str] | None, field: str) -> str:
    return "" if row is None else row.get(field, "")


def recommendation_metadata_value(
    row: dict[str, str] | None,
    primary_field: str,
    fallback_field: str,
) -> str:
    if row is None:
        return ""
    return row.get(primary_field, "") or row.get(fallback_field, "")


def recommendation_source_paths(
    row: dict[str, str] | None,
    recommendation_path: Path | None,
) -> str:
    value = recommendation_value(row, "summary_filter_group_paths")
    if value:
        return value
    if row is None or recommendation_path is None:
        return ""
    return str(recommendation_path)


def split_required_values(value: str) -> list[str]:
    return [item.strip() for item in value.split(";") if item.strip()]


def dedupe_preserve_order(values: list[str]) -> list[str]:
    seen = set()
    result = []
    for value in values:
        if value and value not in seen:
            seen.add(value)
            result.append(value)
    return result


def recommended_rows(path: Path, allowed_stages: set[str]) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row.get("recommended", "").lower() == "true"
            and recommendation_stage_allowed(row, allowed_stages)
        ]


def recommendation_stage_allowed(row: dict[str, str], allowed_stages: set[str]) -> bool:
    if not allowed_stages:
        return True
    stage = (
        row.get("next_recommendation_stage", "")
        or row.get("summary_filter_group_next_stage", "")
    )
    return not stage or stage in allowed_stages


def write_plan(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
