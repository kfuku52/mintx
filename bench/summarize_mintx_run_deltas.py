#!/usr/bin/env python3
"""Summarize metric deltas between paired MinTx runs or compare summaries."""

from __future__ import annotations

import argparse
import math
import shlex
import sys
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from typing import Union

if __package__:
    from .mintx_metrics import (
        ReportDestination,
        _RunPattern,
        _file_path,
        _file_path_string,
        _metric_key,
        expand_pattern,
        finite_ratio,
        format_threshold,
        preflight_report,
        print_output_path,
        read_metric_tsv,
        read_wide_tsv,
        write_lf_tsv,
        write_report_tsv,
    )
else:
    from mintx_metrics import (
        ReportDestination,
        _RunPattern,
        _file_path,
        _file_path_string,
        _metric_key,
        expand_pattern,
        finite_ratio,
        format_threshold,
        preflight_report,
        print_output_path,
        read_metric_tsv,
        read_wide_tsv,
        write_lf_tsv,
        write_report_tsv,
    )


DeltaRequirement = tuple[str, str, float]
FileIdentity = tuple[int, int]
GroupKey = tuple[tuple[str, str], ...]
GroupNumericValues = dict[tuple[GroupKey, str, str], dict[str, list[float]]]


DEFAULT_EVAL_METRICS = [
    "full_transcript_recall",
    "full_interval_or_truth_contained_recall",
    "interval_covered_recall",
    "interval_covered_25_recall",
    "interval_covered_50_recall",
    "interval_covered_75_recall",
    "partial_interval_recall",
    "mean_transcript_coverage",
    "full_interval_or_truth_contained_coverage_gap",
    "full_interval_or_truth_contained_conversion_rate",
    "full_transcript_coverage_gap",
    "full_transcript_conversion_rate",
    "full_transcript_kmer_recall",
    "mean_transcript_kmer_coverage",
    "full_transcript_kmer_coverage_gap",
    "full_transcript_kmer_conversion_rate",
    "interval_covered_transcripts",
    "interval_covered_25_transcripts",
    "interval_covered_50_transcripts",
    "interval_covered_75_transcripts",
    "partial_interval_transcripts",
    "kmer_recall",
    "kmer_precision",
    "uncontained_contigs",
    "path_chimeric_records",
    "record_inflation",
    "assembly_records",
    "assembly_bases",
]

DEFAULT_REPORT_METRICS = [
    "component_prune_exact_delete_preset",
    "component_path_exact_delete_prune_min_deleted_bases",
    "component_path_exact_delete_prune_max_source_targets",
    "component_path_exact_delete_prune_max_abundance_fraction_ratio",
    "component_path_exact_delete_prune_max_target_unique_kmers",
    "component_path_exact_delete_prune_soft_normal_only",
    "component_path_exact_delete_pruned_paths",
    "component_path_exact_delete_prune_tier_protected_paths",
    "component_path_exact_delete_prune_unique_kmer_protected_paths",
]

FIELDNAMES = [
    "row_type",
    "seed",
    "source",
    "metric",
    "status",
    "base",
    "new",
    "delta",
    "ratio",
    "base_path",
    "new_path",
    "note",
    "summary_filter_group_required_report_sum",
    "summary_filter_group_required_eval_sum_delta",
    "summary_filter_group_candidate_delta_gate",
    "summary_filter_group_required_summary_sum_delta",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "summary_filter_group_replay_phase",
    "summary_filter_group_replay_order",
]


@dataclass
class SummaryFilterGroup:
    filters: dict[str, str]
    source_paths: list[Path]
    summary_filter_group_paths: list[str]
    candidate_delta_gates: list[str]
    required_eval_sum_deltas: list[str]
    required_report_sums: list[str]
    required_summary_sum_deltas: list[str]
    next_stages: list[str]
    replay_phases: list[str]
    replay_orders: list[str]

    @property
    def key(self) -> GroupKey:
        # Distinct filter tuples can have the same comma-separated display label.
        return tuple(sorted(self.filters.items()))


_GroupMatch = tuple[int, SummaryFilterGroup]
_GroupsByValue = dict[tuple[str, ...], list[_GroupMatch]]


@dataclass
class _SummaryFilterGroupIndex:
    by_columns: dict[tuple[str, ...], _GroupsByValue]

    def matches(
        self, row: dict[str, str], other: dict[str, str] | None = None
    ) -> Iterator[_GroupMatch]:
        for columns, by_value in self.by_columns.items():
            # Missing columns yield None, distinct from an explicit empty string.
            values = tuple(map(row.get, columns))
            matches = by_value.get(values)
            if matches and (other is None or tuple(map(other.get, columns)) == values):
                yield from matches


_GroupFilters = Union[list[SummaryFilterGroup], _SummaryFilterGroupIndex]


def _prepare_group_filters(groups: list[SummaryFilterGroup]) -> _GroupFilters:
    if len(groups) < 2:
        return groups
    columns = [tuple(sorted(group.filters)) for group in groups]
    if len(set(columns)) == len(groups):
        # With distinct column sets a scan can stop at each group's first mismatch.
        return groups
    by_columns: dict[tuple[str, ...], _GroupsByValue] = {}
    for position, (keys, group) in enumerate(zip(columns, groups)):
        values = tuple(group.filters[key] for key in keys)
        by_columns.setdefault(keys, {}).setdefault(values, []).append((position, group))
    return _SummaryFilterGroupIndex(by_columns)


def parse_tolerance(value: str) -> float:
    tolerance = parse_float(value)
    if tolerance is None or tolerance < 0:
        raise argparse.ArgumentTypeError("must be a finite nonnegative number")
    return tolerance


def normalize_tolerance_args(argv: list[str]) -> list[str]:
    # argparse treats -inf and -1e-3 as options unless attached with '='.
    result: list[str] = []
    for arg in argv:
        if result and result[-1] == "--tolerance" and arg.startswith("-") and not arg.startswith("--"):
            result[-1] = f"--tolerance={arg}"
        else:
            result.append(arg)
    return result


def unique_selections(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(values))


def validate_group_options(args: argparse.Namespace) -> None:
    if args.summary_filter_groups:
        return
    if args.summary_filter_group_next_stage is not None:
        raise SystemExit("--summary-filter-group-next-stage requires --summary-filter-groups")
    if args.summary_filter_group_compare_variant is not None:
        raise SystemExit("--summary-filter-group-compare-variant requires --summary-filter-groups")
    if args.require_summary_filter_group_candidate_delta_gates:
        raise SystemExit("--require-summary-filter-group-candidate-delta-gates requires --summary-filter-groups")


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Seeds count once across --seed and --seeds. Metrics count once per "
            "source (--eval-metric, --report-metric, --summary-metric). Both keep "
            "first-seen order. "
            "Without --summary-key, --base-summary and --new-summary files are "
            "paired in order. Either file may be reused, but repeating the same "
            "ordered pair is an error even with symlinks, hard links or different "
            "--summary-label values. "
            "Two-column run eval and report TSVs may be headerless or use metric/value "
            "or key/value headers in either order. Wider TSVs use named columns or the "
            "first two columns. Duplicate metric names within a file are rejected."
        ),
    )
    runs = parser.add_argument_group(
        "Run pattern mode",
        "Use --base-pattern and --new-pattern with at least one seed. "
        "--seed and --seeds are only valid in this mode.",
    )
    runs.add_argument("--base-pattern", action=_RunPattern, help="baseline root pattern with optional {seed}")
    runs.add_argument("--new-pattern", action=_RunPattern, help="candidate root pattern with optional {seed}")
    runs.add_argument(
        "--seeds",
        action="extend",
        type=lambda value: value.split(","),
        default=[],
        help="comma-separated seed list, repeatable",
    )
    runs.add_argument(
        "--seed", dest="seeds", metavar="SEED", action="append", help="seed to compare, repeatable"
    )
    runs.add_argument("--variant", default="memory", help="run subdirectory (use '.' for root)")
    runs.add_argument(
        "--eval-name",
        type=_file_path_string,
        default="mintx.eval.tsv",
        help="run evaluation TSV (default: %(default)s)",
    )
    runs.add_argument(
        "--report-name",
        type=_file_path_string,
        default="mintx.report.tsv",
        help="run report TSV (default: %(default)s)",
    )
    summaries = parser.add_argument_group(
        "Summary mode",
        "Use --base-summary and --new-summary. Files pair in order by default. "
        "Pairing keys, labels and summary filters are valid only in summary mode. "
        "--summary-key and --summary-label cannot be used together. "
        "If a key starts with its source prefix (eval_ or report_) and that header exists, "
        "use the literal header even if its cell is empty. "
        "For unqualified keys, prefer eval_KEY or report_KEY over KEY.",
    )
    summaries.add_argument(
        "--base-summary",
        action="append",
        type=_file_path,
        default=[],
        help="baseline wide compare/panel summary TSV; may be repeated",
    )
    summaries.add_argument(
        "--new-summary",
        action="append",
        type=_file_path,
        default=[],
        help="candidate wide compare/panel summary TSV; may be repeated",
    )
    summaries.add_argument(
        "--summary-key",
        action="append",
        default=[],
        help="column used to pair multi-row summaries; may be repeated",
    )
    summaries.add_argument(
        "--summary-label",
        action="append",
        default=[],
        help="display label for a single-row summary pair, repeatable",
    )
    summaries.add_argument(
        "--summary-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help=(
            "filter both summaries by exact value, repeatable. KEY= requires "
            "an existing column with an empty value. The last value per key "
            "wins per flag. Side-specific filters override shared filters."
        ),
    )
    summaries.add_argument(
        "--base-summary-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="keep only baseline summary rows with this value; may be repeated",
    )
    summaries.add_argument(
        "--new-summary-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="keep only candidate summary rows with this value; may be repeated",
    )
    summaries.add_argument(
        "--summary-filter-groups",
        action="append",
        type=_file_path,
        default=[],
        metavar="TSV",
        help=(
            "repeatable TSV of passing or recommended groups, matched with OR "
            "on both sides. Use 'all' or nonempty KEY=VALUE clauses separated "
            "by commas (legacy '|'). To preserve literal commas and pipes, "
            "summary_filters tokens must reproduce the group exactly in order. "
            "Repeated keys must agree within a group. "
            "Each group uses the highest required_report_sum minimum per key."
        ),
    )
    summaries.add_argument(
        "--summary-filter-group-next-stage",
        help=(
            "requires --summary-filter-groups. Keep only rows where the stage "
            "(next_recommendation_stage or summary_filter_group_next_stage) "
            "is empty or matches this value"
        ),
    )
    summaries.add_argument(
        "--summary-filter-group-compare-variant",
        help=(
            "requires --summary-filter-groups. Keep rows whose compare_variant "
            "is empty or matches this value"
        ),
    )
    summaries.add_argument(
        "--require-summary-filter-group-candidate-delta-gates",
        action="store_true",
        help=(
            "requires --summary-filter-groups with candidate_delta_gate values. "
            "Enforce those gates as aggregate summary sum-delta requirements"
        ),
    )
    parser.add_argument(
        "--eval-metric",
        action="append",
        type=_metric_key,
        default=[],
        help="evaluation metric to summarize; defaults to preferred quality metrics",
    )
    parser.add_argument(
        "--report-metric",
        action="append",
        type=_metric_key,
        default=[],
        help="report metric to summarize; defaults to exact-prune report metrics",
    )
    summaries.add_argument(
        "--summary-metric",
        action="append",
        type=_metric_key,
        default=[],
        help=(
            "raw wide-summary metric column to summarize in --base-summary/--new-summary mode; "
            "useful for compare.py sidecar columns such as recall_failure_completion_*"
        ),
    )
    parser.add_argument(
        "--require-eval-nonnegative",
        action="append",
        type=_metric_key,
        default=[],
        help="fail if candidate-baseline delta is below -tolerance for this eval metric",
    )
    parser.add_argument(
        "--require-eval-nonincreasing",
        action="append",
        type=_metric_key,
        default=[],
        help="fail if candidate-baseline delta is above tolerance for this eval metric",
    )
    parser.add_argument(
        "--require-new-report",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help=(
            "fail unless each candidate report contains KEY with exactly VALUE. "
            "KEY= requires a present key with an empty value. "
            "May be repeated if values for the same key agree."
        ),
    )
    parser.add_argument(
        "--require-new-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help=(
            "fail unless the candidate numeric report values sum to at least VALUE. "
            "For repeated keys, the highest minimum applies."
        ),
    )
    parser.add_argument(
        "--require-aggregate-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help=(
            "fail unless the aggregate sum of candidate-baseline eval deltas "
            "satisfies KEY<=VALUE or KEY>=VALUE; useful to require an "
            "artifact-count drop after a non-default cleanup fires"
        ),
    )
    summaries.add_argument(
        "--require-aggregate-summary-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help=(
            "summary mode only: fail unless the aggregate sum of candidate-baseline "
            "raw wide-summary column deltas satisfies KEY<=VALUE or KEY>=VALUE"
        ),
    )
    parser.add_argument(
        "--tolerance",
        type=parse_tolerance,
        default=1e-12,
        help="finite nonnegative gate tolerance (default: %(default)s)",
    )
    parser.add_argument("--out", "-o", type=_file_path, help="write TSV here; stdout when omitted")
    args = parser.parse_args(normalize_tolerance_args(sys.argv[1:]))

    required_aggregate_eval_sum_delta = parse_delta_requirements(
        args.require_aggregate_eval_sum_delta,
        "--require-aggregate-eval-sum-delta",
    )
    required_aggregate_summary_sum_delta = parse_delta_requirements(
        args.require_aggregate_summary_sum_delta,
        "--require-aggregate-summary-sum-delta",
    )
    eval_metrics = with_required_eval_metrics(
        unique_selections(args.eval_metric) or DEFAULT_EVAL_METRICS,
        required_aggregate_eval_sum_delta,
        args.require_eval_nonnegative,
        args.require_eval_nonincreasing,
    )
    summary_metrics = with_required_metric_list(
        unique_selections(args.summary_metric),
        required_aggregate_summary_sum_delta,
    )
    report_metrics = unique_selections(args.report_metric) or DEFAULT_REPORT_METRICS
    required_new_report = parse_key_values(args.require_new_report, reject_conflicts=True)
    required_new_report_sum = parse_minimum_sum_requirements(args.require_new_report_sum)
    report_metrics = with_required_report_metrics(report_metrics, required_new_report_sum)
    summary_mode = bool(args.base_summary or args.new_summary)
    pattern_mode = bool(args.base_pattern or args.new_pattern)
    if summary_mode and pattern_mode:
        raise SystemExit("use either --base-summary/--new-summary or --base-pattern/--new-pattern")
    if args.summary_filter_groups and not summary_mode:
        raise SystemExit("--summary-filter-groups requires --base-summary/--new-summary")
    if (summary_metrics or required_aggregate_summary_sum_delta) and not summary_mode:
        raise SystemExit("--summary-metric and --require-aggregate-summary-sum-delta require summary mode")
    if summary_mode:
        preflight, conflict = preflight_report(
            args.out, chain(args.base_summary, args.new_summary, args.summary_filter_groups)
        )
        if conflict:
            raise SystemExit(conflict)
        rows, failed = summarize_summaries(
            args,
            eval_metrics,
            report_metrics,
            summary_metrics,
            required_new_report,
            required_new_report_sum,
            required_aggregate_eval_sum_delta,
            required_aggregate_summary_sum_delta,
        )
    else:
        if not args.base_pattern or not args.new_pattern:
            raise SystemExit("--base-pattern and --new-pattern are required outside summary mode")
        seeds = parse_seed_args(repeated=args.seeds)
        if not seeds:
            raise SystemExit("at least one seed is required via --seeds or --seed")
        for option, values in (
            ("--summary-key", args.summary_key),
            ("--summary-label", args.summary_label),
            ("--summary-filter", args.summary_filter),
            ("--base-summary-filter", args.base_summary_filter),
            ("--new-summary-filter", args.new_summary_filter),
        ):
            if values:
                raise SystemExit(f"{option} requires summary mode (--base-summary/--new-summary)")
        validate_group_options(args)
        preflight, conflict = preflight_report(args.out, run_input_paths(args, seeds), protect_missing=True)
        if conflict:
            raise SystemExit(conflict)
        rows, failed = summarize_runs(
            args,
            seeds,
            eval_metrics,
            report_metrics,
            required_new_report,
            required_new_report_sum,
            required_aggregate_eval_sum_delta,
        )
    write_tsv(args.out, rows, preflight=preflight)
    return 1 if failed else 0


def parse_seed_args(csv_seeds: str = "", repeated: Iterable[str] = ()) -> list[str]:
    stripped = (seed.strip() for seed in [*csv_seeds.split(","), *repeated])
    return unique_selections(seed for seed in stripped if seed)


def run_input_paths(args: argparse.Namespace, seeds: list[str]) -> Iterator[Path]:
    for seed in seeds:
        for pattern in (args.base_pattern, args.new_pattern):
            root = run_output_dir(expand_pattern(pattern, seed), args.variant)
            yield root / args.eval_name
            yield root / args.report_name


def parse_key_values(
    items: list[str],
    option_name: str = "--require-new-report",
    *,
    reject_conflicts: bool = False,
) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise SystemExit(f"expected KEY=VALUE for {option_name}, got {item!r}")
        key, value = item.split("=", 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        if reject_conflicts and key in parsed and parsed[key] != value:
            raise SystemExit(
                f"conflicting {option_name} values for {key!r}: {parsed[key]!r} and {value!r}"
            )
        parsed[key] = value
    return parsed


def parse_minimum_sum_requirements(
    items: list[str],
    option_name: str = "--require-new-report-sum",
) -> dict[str, float]:
    parsed: dict[str, float] = {}
    for item in items:
        if ">=" not in item:
            raise SystemExit(f"expected KEY>=VALUE for {option_name}, got {item!r}")
        key, value_text = item.split(">=", 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        try:
            value = float(value_text)
        except ValueError as exc:
            raise SystemExit(
                f"invalid numeric value in {option_name} {item!r}"
            ) from exc
        if not math.isfinite(value):
            raise SystemExit(f"non-finite value in {option_name} {item!r}")
        if key not in parsed or value > parsed[key]:
            parsed[key] = value
    return parsed


def parse_delta_requirements(items: list[str], option_name: str) -> list[DeltaRequirement]:
    parsed: list[DeltaRequirement] = []
    for item in items:
        operator = ""
        if "<=" in item:
            operator = "<="
        elif ">=" in item:
            operator = ">="
        if not operator:
            raise SystemExit(f"expected KEY<=VALUE or KEY>=VALUE for {option_name}, got {item!r}")
        key, value_text = item.split(operator, 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        try:
            value = float(value_text)
        except ValueError as exc:
            raise SystemExit(f"invalid numeric value in {option_name} {item!r}") from exc
        if not math.isfinite(value):
            raise SystemExit(f"non-finite value in {option_name} {item!r}")
        parsed.append((key, operator, value))
    return parsed


def with_required_eval_metrics(
    eval_metrics: list[str],
    required_aggregate_eval_sum_delta: list[DeltaRequirement],
    required_eval_nonnegative: list[str],
    required_eval_nonincreasing: list[str],
) -> list[str]:
    result = list(eval_metrics)
    seen = set(result)
    for metric, _, _ in required_aggregate_eval_sum_delta:
        if metric not in seen:
            result.append(metric)
            seen.add(metric)
    for metric in required_eval_nonnegative + required_eval_nonincreasing:
        if metric not in seen:
            result.append(metric)
            seen.add(metric)
    return result


def with_required_metric_list(
    metrics: list[str],
    required_aggregate_sum_delta: list[DeltaRequirement],
) -> list[str]:
    result = list(metrics)
    seen = set(result)
    for metric, _, _ in required_aggregate_sum_delta:
        if metric not in seen:
            result.append(metric)
            seen.add(metric)
    return result


def with_required_report_metrics(
    report_metrics: list[str],
    required_new_report_sum: dict[str, float],
) -> list[str]:
    result = list(report_metrics)
    seen = set(result)
    for metric in required_new_report_sum:
        if metric not in seen:
            result.append(metric)
            seen.add(metric)
    return result


def summarize_runs(
    args: argparse.Namespace,
    seeds: list[str],
    eval_metrics: list[str],
    report_metrics: list[str],
    required_new_report: dict[str, str],
    required_new_report_sum: dict[str, float],
    required_aggregate_eval_sum_delta: list[DeltaRequirement],
) -> tuple[list[dict[str, str]], bool]:
    rows: list[dict[str, str]] = []
    numeric_values: dict[tuple[str, str], dict[str, list[float]]] = {}
    failed = False
    for seed in seeds:
        base_root = run_output_dir(expand_pattern(args.base_pattern, seed), args.variant)
        new_root = run_output_dir(expand_pattern(args.new_pattern, seed), args.variant)
        base_eval = read_metric_tsv(base_root / args.eval_name)
        new_eval = read_metric_tsv(new_root / args.eval_name)
        base_report = read_metric_tsv(base_root / args.report_name)
        new_report = read_metric_tsv(new_root / args.report_name)

        for metric in eval_metrics:
            row, values = metric_row(
                "seed_metric",
                seed,
                "eval",
                metric,
                base_eval,
                new_eval,
                base_root / args.eval_name,
                new_root / args.eval_name,
            )
            failed = failed or eval_gate_failed(metric, values, args)
            rows.append(row)
            add_numeric_values(numeric_values, "eval", metric, values)

        for metric in report_metrics:
            row, values = metric_row(
                "seed_metric",
                seed,
                "report",
                metric,
                base_report,
                new_report,
                base_root / args.report_name,
                new_root / args.report_name,
            )
            rows.append(row)
            add_numeric_values(numeric_values, "report", metric, values)

        failed = add_new_report_requirements(
            rows, new_report, required_new_report, seed, new_root / args.report_name,
        ) or failed

    for (source, metric), values in sorted(numeric_values.items()):
        rows.append(aggregate_row("aggregate_mean", source, metric, values, len(seeds), mean))
        rows.append(aggregate_row("aggregate_sum", source, metric, values, len(seeds), sum_values))

    failed = add_new_report_sum_requirements(
        rows,
        numeric_values,
        required_new_report_sum,
        len(seeds),
        args.tolerance,
    ) or failed
    failed = add_aggregate_eval_sum_delta_requirements(
        rows,
        numeric_values,
        required_aggregate_eval_sum_delta,
        len(seeds),
        args.tolerance,
    ) or failed
    return rows, failed


def summarize_summaries(
    args: argparse.Namespace,
    eval_metrics: list[str],
    report_metrics: list[str],
    summary_metrics: list[str],
    required_new_report: dict[str, str],
    required_new_report_sum: dict[str, float],
    required_aggregate_eval_sum_delta: list[DeltaRequirement],
    required_aggregate_summary_sum_delta: list[DeltaRequirement],
) -> tuple[list[dict[str, str]], bool]:
    if not args.base_summary or not args.new_summary:
        raise SystemExit("--base-summary and --new-summary are both required in summary mode")
    if len(args.base_summary) != len(args.new_summary):
        raise SystemExit("--base-summary and --new-summary must be repeated the same number of times")
    if args.summary_label and len(args.summary_label) != len(args.base_summary):
        raise SystemExit("--summary-label must be repeated once per summary pair")
    if args.seeds:
        raise SystemExit("--seed and --seeds require run pattern mode (--base-pattern/--new-pattern)")
    if args.summary_key and args.summary_label:
        raise SystemExit("--summary-key and --summary-label cannot be used together")
    validate_group_options(args)

    shared_filters = parse_key_values(args.summary_filter, "--summary-filter")
    base_filters = shared_filters | parse_key_values(args.base_summary_filter, "--base-summary-filter")
    new_filters = shared_filters | parse_key_values(args.new_summary_filter, "--new-summary-filter")
    summary_filter_groups = read_summary_filter_groups(
        args.summary_filter_groups,
        args.require_summary_filter_group_candidate_delta_gates,
        args.summary_filter_group_next_stage or "",
        args.summary_filter_group_compare_variant or "",
    )
    filter_group_report_sum_requirements = summary_filter_group_required_report_sums(
        summary_filter_groups,
        "--summary-filter-groups required_report_sum",
    )
    filter_group_eval_requirements = summary_filter_group_required_eval_sum_deltas(
        summary_filter_groups,
        "--summary-filter-groups required_eval_sum_delta",
    )
    filter_group_summary_requirements = summary_filter_group_candidate_delta_requirements(
        summary_filter_groups,
        "--require-summary-filter-group-candidate-delta-gates",
    )
    filter_group_required_summary_requirements = (
        summary_filter_group_required_summary_sum_deltas(
            summary_filter_groups,
            "--summary-filter-groups required_summary_sum_delta",
        )
    )
    if (
        args.require_summary_filter_group_candidate_delta_gates
        and not filter_group_summary_requirements
    ):
        raise SystemExit("summary filter groups contain no candidate_delta_gate values")
    if filter_group_summary_requirements:
        summary_metrics = with_required_metric_list(
            summary_metrics,
            filter_group_summary_requirements,
        )
    if filter_group_required_summary_requirements:
        summary_metrics = with_required_metric_list(
            summary_metrics,
            filter_group_required_summary_requirements,
        )
    if filter_group_eval_requirements:
        eval_metrics = with_required_metric_list(
            eval_metrics,
            filter_group_eval_requirements,
        )
    if filter_group_report_sum_requirements:
        report_metrics = with_required_report_metrics(
            report_metrics,
            filter_group_report_sum_requirements,
        )

    group_filters = _prepare_group_filters(summary_filter_groups)
    pairs = summary_pairs(
        args.base_summary,
        args.new_summary,
        args.summary_key,
        args.summary_label,
        base_filters,
        new_filters,
        group_filters,
    )
    rows: list[dict[str, str]] = []
    rows.extend(summary_filter_group_rows(summary_filter_groups))
    numeric_values: dict[tuple[str, str], dict[str, list[float]]] = {}
    group_numeric_values: GroupNumericValues = {}
    group_expected: dict[GroupKey, int] = {}
    failed = False
    for pair in pairs:
        pair_group_keys = [
            group.key for group in matching_summary_filter_groups(pair, group_filters)
        ]
        for group_key in pair_group_keys:
            group_expected[group_key] = group_expected.get(group_key, 0) + 1

        base_eval = summary_metric_values(pair["base_row"], "eval")
        new_eval = summary_metric_values(pair["new_row"], "eval")
        base_report = summary_metric_values(pair["base_row"], "report")
        new_report = summary_metric_values(pair["new_row"], "report")

        for metric in eval_metrics:
            row, values = metric_row(
                "summary_metric",
                pair["label"],
                "eval",
                metric,
                base_eval,
                new_eval,
                pair["base_path"],
                pair["new_path"],
            )
            failed = failed or eval_gate_failed(metric, values, args)
            rows.append(row)
            add_numeric_values(numeric_values, "eval", metric, values)
            for group_key in pair_group_keys:
                add_group_numeric_values(group_numeric_values, group_key, "eval", metric, values)

        for metric in report_metrics:
            row, values = metric_row(
                "summary_metric",
                pair["label"],
                "report",
                metric,
                base_report,
                new_report,
                pair["base_path"],
                pair["new_path"],
            )
            rows.append(row)
            add_numeric_values(numeric_values, "report", metric, values)
            for group_key in pair_group_keys:
                add_group_numeric_values(group_numeric_values, group_key, "report", metric, values)

        for metric in summary_metrics:
            row, values = metric_row(
                "summary_metric",
                pair["label"],
                "summary",
                metric,
                pair["base_row"],
                pair["new_row"],
                pair["base_path"],
                pair["new_path"],
            )
            rows.append(row)
            add_numeric_values(numeric_values, "summary", metric, values)
            for group_key in pair_group_keys:
                add_group_numeric_values(group_numeric_values, group_key, "summary", metric, values)

        failed = add_new_report_requirements(
            rows, new_report, required_new_report, pair["label"], pair["new_path"],
        ) or failed

    for (source, metric), values in sorted(numeric_values.items()):
        rows.append(aggregate_row("aggregate_mean", source, metric, values, len(pairs), mean))
        rows.append(aggregate_row("aggregate_sum", source, metric, values, len(pairs), sum_values))

    failed = add_new_report_sum_requirements(
        rows,
        numeric_values,
        required_new_report_sum,
        len(pairs),
        args.tolerance,
    ) or failed
    failed = add_aggregate_eval_sum_delta_requirements(
        rows,
        numeric_values,
        required_aggregate_eval_sum_delta,
        len(pairs),
        args.tolerance,
    ) or failed
    failed = add_aggregate_sum_delta_requirements(
        rows,
        numeric_values,
        "summary",
        "aggregate_summary_sum_delta_requirement",
        required_aggregate_summary_sum_delta,
        len(pairs),
        args.tolerance,
    ) or failed
    failed = add_summary_filter_group_candidate_delta_gate_requirements(
        rows,
        group_numeric_values,
        group_expected,
        summary_filter_groups,
        args.tolerance,
    ) or failed
    failed = add_summary_filter_group_required_summary_delta_requirements(
        rows,
        group_numeric_values,
        group_expected,
        summary_filter_groups,
        args.tolerance,
    ) or failed
    failed = add_summary_filter_group_eval_delta_requirements(
        rows,
        group_numeric_values,
        group_expected,
        summary_filter_groups,
        args.tolerance,
    ) or failed
    failed = add_summary_filter_group_report_sum_requirements(
        rows,
        group_numeric_values,
        group_expected,
        summary_filter_groups,
        args.tolerance,
    ) or failed
    return rows, failed


def summary_file_identity(path: Path) -> FileIdentity:
    try:
        info = path.stat()
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror or exc}") from exc
    return info.st_dev, info.st_ino


def summary_pairs(
    base_paths: list[Path],
    new_paths: list[Path],
    keys: list[str],
    labels: list[str],
    base_filters: dict[str, str],
    new_filters: dict[str, str],
    group_filters: _GroupFilters,
) -> list[dict[str, object]]:
    pairs: list[dict[str, object]] = []
    if keys:
        base_index: dict[tuple[str, ...], tuple[Path, dict[str, str]]] = {}
        new_index: dict[tuple[str, ...], tuple[Path, dict[str, str]]] = {}
        for path in base_paths:
            add_summary_rows_to_index(
                base_index, path, keys, base_filters, group_filters, "baseline"
            )
        for path in new_paths:
            add_summary_rows_to_index(
                new_index, path, keys, new_filters, group_filters, "candidate"
            )
        base_keys = set(base_index)
        new_keys = set(new_index)
        if base_keys != new_keys:
            only_base = sorted(base_keys - new_keys)
            only_new = sorted(new_keys - base_keys)
            raise SystemExit(
                "summary key mismatch: "
                f"baseline_only={format_key_list(only_base)}; "
                f"candidate_only={format_key_list(only_new)}"
            )
        for key in sorted(base_index):
            base_path, base_row = base_index[key]
            new_path, new_row = new_index[key]
            pairs.append(
                {
                    "label": format_summary_key(keys, key),
                    "base_path": base_path,
                    "new_path": new_path,
                    "base_row": base_row,
                    "new_row": new_row,
                }
            )
        if not pairs:
            raise SystemExit("summary filters matched no paired rows")
        return pairs

    seen_pairs: dict[tuple[FileIdentity, FileIdentity], int] = {}
    for index, (base_path, new_path) in enumerate(zip(base_paths, new_paths), start=1):
        identity = (summary_file_identity(base_path), summary_file_identity(new_path))
        if identity in seen_pairs:
            raise SystemExit(
                f"duplicate summary pair {index} (same files as pair {seen_pairs[identity]}): "
                f"--base-summary {base_path} --new-summary {new_path}"
            )
        seen_pairs[identity] = index
        base_rows = filtered_summary_rows(base_path, base_filters, group_filters)
        new_rows = filtered_summary_rows(new_path, new_filters, group_filters)
        if len(base_rows) != 1 or len(new_rows) != 1:
            raise SystemExit(
                "summary mode without --summary-key requires exactly one row per filtered file: "
                f"{base_path} has {len(base_rows)}, {new_path} has {len(new_rows)}"
            )
        label = labels[index - 1] if labels else default_summary_label(base_path, new_path, index)
        pairs.append(
            {
                "label": label,
                "base_path": base_path,
                "new_path": new_path,
                "base_row": base_rows[0],
                "new_row": new_rows[0],
            }
        )
    return pairs


def add_summary_rows_to_index(
    rows_by_key: dict[tuple[str, ...], tuple[Path, dict[str, str]]],
    path: Path,
    keys: list[str],
    filters: dict[str, str],
    group_filters: _GroupFilters,
    side: str,
) -> None:
    for row in filtered_summary_rows(path, filters, group_filters):
        key = tuple(row.get(column, "") for column in keys)
        if any(value == "" for value in key):
            missing = [column for column, value in zip(keys, key) if value == ""]
            raise SystemExit(f"{path} {side} summary row is missing key column(s): {','.join(missing)}")
        if key in rows_by_key:
            raise SystemExit(f"duplicate {side} summary key in {path}: {format_summary_key(keys, key)}")
        rows_by_key[key] = (path, row)


def filtered_summary_rows(
    path: Path,
    filters: dict[str, str],
    group_filters: _GroupFilters,
) -> list[dict[str, str]]:
    _, rows = read_wide_tsv(path)
    if filters:
        rows = [
            row
            for row in rows
            if all(row.get(key) == value for key, value in filters.items())
        ]
    if isinstance(group_filters, _SummaryFilterGroupIndex):
        rows = [row for row in rows if any(group_filters.matches(row))]
    elif group_filters:
        rows = [
            row
            for row in rows
            if any(
                row_matches_summary_filter_group(row, group_filter)
                for group_filter in group_filters
            )
        ]
    return rows


def read_summary_filter_groups(
    paths: list[Path],
    collect_candidate_delta_gates: bool = False,
    next_stage: str = "",
    compare_variant: str = "",
) -> list[SummaryFilterGroup]:
    if not paths:
        return []
    groups: dict[GroupKey, list[dict[str, str]]] = {}
    source_paths: dict[GroupKey, set[Path]] = {}
    summary_filter_group_paths: dict[GroupKey, list[str]] = {}
    candidate_delta_gates: dict[GroupKey, set[str]] = {}
    required_eval_sum_deltas: dict[GroupKey, set[str]] = {}
    required_report_sums: dict[GroupKey, set[str]] = {}
    required_summary_sum_deltas: dict[GroupKey, set[str]] = {}
    next_stages: dict[GroupKey, set[str]] = {}
    replay_phases: dict[GroupKey, set[str]] = {}
    replay_orders: dict[GroupKey, set[str]] = {}
    for path in paths:
        _, table_rows = read_wide_tsv(path)
        for row in table_rows:
            row_stages = summary_filter_group_row_stages(row)
            if len(row_stages) > 1:
                raise SystemExit(
                    f"{path} summary filter group row has conflicting stage metadata "
                    f"for group {row.get('group', '')!r}: "
                    f"{','.join(sorted(row_stages))}"
                )
            if next_stage and row_stages and next_stage not in row_stages:
                continue
            row_compare_variant = row.get("compare_variant", "").strip()
            if (
                compare_variant
                and row_compare_variant
                and safe_label(row_compare_variant) != safe_label(compare_variant)
            ):
                continue
            group = parse_summary_filter_group(
                row.get("group", ""), path, row.get("summary_filters", "")
            )
            key = tuple(sorted(group.items()))
            groups.setdefault(key, []).append(row)
            source_paths.setdefault(key, set()).add(path)
            if collect_candidate_delta_gates and summary_filter_group_row_passes(row):
                gate = row.get("candidate_delta_gate", "").strip()
                if gate:
                    candidate_delta_gates.setdefault(key, set()).add(gate)
            if summary_filter_group_row_passes(row):
                append_unique_values(
                    summary_filter_group_paths.setdefault(key, []),
                    summary_filter_group_row_paths(row, path),
                )
                for value in row_stages:
                    next_stages.setdefault(key, set()).add(value)
                for requirement in split_required_delta_field(
                    row.get("required_eval_sum_delta", "")
                ):
                    required_eval_sum_deltas.setdefault(key, set()).add(requirement)
                for requirement in split_required_report_sum_field(
                    row.get("required_report_sum", "")
                ):
                    required_report_sums.setdefault(key, set()).add(requirement)
                for requirement in split_required_delta_field(
                    row.get("required_summary_sum_delta", "")
                ):
                    required_summary_sum_deltas.setdefault(key, set()).add(requirement)
                for value in summary_filter_group_row_metadata_values(
                    row,
                    "next_replay_phase",
                    "summary_filter_group_replay_phase",
                ):
                    replay_phases.setdefault(key, set()).add(value)
                for value in summary_filter_group_row_metadata_values(
                    row,
                    "next_replay_order",
                    "summary_filter_group_replay_order",
                ):
                    replay_orders.setdefault(key, set()).add(value)
    passing = [
        key
        for key, rows in groups.items()
        if rows and all(summary_filter_group_row_passes(row) for row in rows)
    ]
    if not passing:
        raise SystemExit("summary filter groups contain no passing groups")
    groups_out = [
        SummaryFilterGroup(
            dict(key),
            sorted(source_paths[key], key=str),
            summary_filter_group_paths.get(key, []),
            sorted(candidate_delta_gates.get(key, set())),
            sorted(required_eval_sum_deltas.get(key, set())),
            sorted(required_report_sums.get(key, set())),
            sorted(required_summary_sum_deltas.get(key, set())),
            sorted(next_stages.get(key, set())),
            sorted(replay_phases.get(key, set())),
            sorted(replay_orders.get(key, set())),
        )
        for key in sorted(passing)
    ]
    groups_out.sort(key=summary_filter_group_sort_key)
    return groups_out


def summary_filter_group_sort_key(
    group: SummaryFilterGroup,
) -> tuple[float, str, GroupKey]:
    return (
        min_numeric_metadata_value(group.replay_orders),
        ";".join(group.replay_phases),
        group.key,
    )


def min_numeric_metadata_value(values: list[str]) -> float:
    best = math.inf
    for value in values:
        try:
            best = min(best, float(value))
        except ValueError:
            continue
    return best


def summary_filter_group_candidate_delta_requirements(
    groups: list[SummaryFilterGroup],
    option_name: str,
) -> list[DeltaRequirement]:
    gates: list[str] = []
    seen = set()
    for group in groups:
        for gate in group.candidate_delta_gates:
            if gate not in seen:
                seen.add(gate)
                gates.append(gate)
    return parse_delta_requirements(gates, option_name)


def summary_filter_group_required_eval_sum_deltas(
    groups: list[SummaryFilterGroup],
    option_name: str,
) -> list[DeltaRequirement]:
    requirements: list[str] = []
    seen = set()
    for group in groups:
        for requirement in group.required_eval_sum_deltas:
            if requirement not in seen:
                seen.add(requirement)
                requirements.append(requirement)
    return parse_delta_requirements(requirements, option_name)


def summary_filter_group_required_summary_sum_deltas(
    groups: list[SummaryFilterGroup],
    option_name: str,
) -> list[DeltaRequirement]:
    requirements: list[str] = []
    seen = set()
    for group in groups:
        for requirement in group.required_summary_sum_deltas:
            if requirement not in seen:
                seen.add(requirement)
                requirements.append(requirement)
    return parse_delta_requirements(requirements, option_name)


def summary_filter_group_required_report_sums(
    groups: list[SummaryFilterGroup],
    option_name: str,
) -> dict[str, float]:
    requirements: list[str] = []
    seen = set()
    for group in groups:
        for requirement in group.required_report_sums:
            if requirement not in seen:
                seen.add(requirement)
                requirements.append(requirement)
    return parse_minimum_sum_requirements(requirements, option_name)


def split_required_delta_field(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def split_required_report_sum_field(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def summary_filter_group_row_metadata_values(
    row: dict[str, str],
    *fields: str,
) -> list[str]:
    values: list[str] = []
    for field in fields:
        values.extend(split_required_delta_field(row.get(field, "")))
    return values


def summary_filter_group_row_paths(row: dict[str, str], path: Path) -> list[str]:
    values = split_required_delta_field(row.get("summary_filter_group_paths", ""))
    if values:
        return values
    return [str(path)]


def append_unique_values(target: list[str], values: list[str]) -> None:
    seen = set(target)
    for value in values:
        if value and value not in seen:
            seen.add(value)
            target.append(value)


def summary_filter_group_row_stages(row: dict[str, str]) -> set[str]:
    return {
        row.get(field, "").strip()
        for field in ("next_recommendation_stage", "summary_filter_group_next_stage")
        if row.get(field, "").strip()
    }


def summary_filter_group_rows(groups: list[SummaryFilterGroup]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for group in groups:
        row = make_row(
            "summary_filter_group",
            format_summary_filter_group(group.filters),
            "summary",
            "report_sum_group",
            "ok",
            base_path=",".join(str(path) for path in group.source_paths),
            note=summary_filter_group_note(group),
        )
        row["summary_filter_group_next_stage"] = ";".join(group.next_stages)
        row["summary_filter_group_required_report_sum"] = ";".join(
            group.required_report_sums
        )
        row["summary_filter_group_required_eval_sum_delta"] = ";".join(
            group.required_eval_sum_deltas
        )
        row["summary_filter_group_candidate_delta_gate"] = ";".join(
            group.candidate_delta_gates
        )
        row["summary_filter_group_required_summary_sum_delta"] = ";".join(
            group.required_summary_sum_deltas
        )
        row["summary_filter_group_paths"] = ";".join(group.summary_filter_group_paths)
        row["summary_filter_group_replay_phase"] = ";".join(group.replay_phases)
        row["summary_filter_group_replay_order"] = ";".join(group.replay_orders)
        rows.append(row)
    return rows


def parse_summary_filter_group(
    group_text: str, path: Path, summary_filters: str = ""
) -> dict[str, str]:
    if not group_text:
        raise SystemExit(f"{path} summary filter group row is missing group")
    if group_text == "all":
        return {}
    group: dict[str, str] = {}
    for item in split_summary_filter_group_items(group_text, summary_filters):
        if not item:
            raise SystemExit(f"{path} summary filter group has an empty clause: {group_text!r}")
        if "=" not in item:
            raise SystemExit(f"{path} summary filter group is not KEY=VALUE: {group_text!r}")
        key, value = item.split("=", 1)
        if not key:
            raise SystemExit(f"{path} summary filter group has an empty key: {group_text!r}")
        if key in group and group[key] != value:
            raise SystemExit(
                f"{path} summary filter group has conflicting values for {key!r}: {group_text!r}"
            )
        group[key] = value
    return group


def split_summary_filter_group_items(group_text: str, summary_filters: str = "") -> list[str]:
    # The producers quote each KEY=VALUE as one argument, even if it contains separators.
    if summary_filters:
        try:
            tokens = shlex.split(summary_filters)
        except ValueError:
            tokens = []
        items = tokens[1::2]
        if (
            items
            and len(tokens) % 2 == 0
            and all(option == "--variant-delta-summary-filter" for option in tokens[::2])
            and all(item.find("=") > 0 for item in items)
            and ",".join(items) == group_text
        ):
            return items
    return group_text.split("," if "," in group_text else "|")


def summary_filter_group_row_passes(row: dict[str, str]) -> bool:
    for field in ("passes_min_sum", "passes_requirement", "recommended"):
        value = row.get(field, "")
        if value:
            return value.lower() == "true"
    return False


def row_matches_summary_filter_group(
    row: dict[str, str],
    group_filter: SummaryFilterGroup,
) -> bool:
    for key, value in group_filter.filters.items():
        if row.get(key) != value:
            return False
    return True


def matching_summary_filter_groups(
    pair: dict[str, object],
    group_filters: _GroupFilters,
) -> list[SummaryFilterGroup]:
    if not group_filters:
        return []
    base_row = pair["base_row"]
    new_row = pair["new_row"]
    assert isinstance(base_row, dict)
    assert isinstance(new_row, dict)
    if isinstance(group_filters, _SummaryFilterGroupIndex):
        # Overlapping column sets can yield matches out of replay order.
        return [group for _, group in sorted(group_filters.matches(base_row, new_row))]
    return [
        group_filter
        for group_filter in group_filters
        if row_matches_summary_filter_group(base_row, group_filter)
        and row_matches_summary_filter_group(new_row, group_filter)
    ]


def format_summary_filter_group(group_filter: dict[str, str]) -> str:
    if not group_filter:
        return "all"
    return ",".join(f"{key}={value}" for key, value in sorted(group_filter.items()))


def summary_filter_group_hint(group_filter: dict[str, str]) -> str:
    if not group_filter:
        return "matches_all_summary_rows"
    argv = []
    for key, value in sorted(group_filter.items()):
        item = f"{key}={value}"
        if key.startswith("-"):
            argv.append(f"--summary-filter={item}")
        else:
            argv.extend(("--summary-filter", item))
    return shlex.join(argv)


def summary_filter_group_note(group: SummaryFilterGroup) -> str:
    return (
        f"{summary_filter_group_hint(group.filters)};"
        f"candidate_delta_gates={len(group.candidate_delta_gates)};"
        f"required_eval_sum_deltas={len(group.required_eval_sum_deltas)};"
        f"required_report_sums={len(group.required_report_sums)};"
        f"required_summary_sum_deltas={len(group.required_summary_sum_deltas)}"
    )


def summary_metric_values(row: dict[str, str], source: str) -> dict[str, str]:
    prefix = f"{source}_"
    values: dict[str, str] = {}
    for key, value in row.items():
        if key.startswith(prefix):
            alias = key[len(prefix) :]
            # A second prefix can supply a missing alias but cannot override a literal header.
            if alias not in row or not alias.startswith(prefix):
                values[alias] = value
        values.setdefault(key, value)
    return values


def default_summary_label(base_path: Path, new_path: Path, index: int) -> str:
    if base_path.parent.name and base_path.name == new_path.name:
        return f"{index}:{base_path.parent.name}->{new_path.parent.name}"
    return str(index)


def safe_label(text: str) -> str:
    label = "".join(ch if ch.isalnum() or ch in "._-" else "-" for ch in text.strip())
    label = label.strip(".-_")
    if not label:
        raise SystemExit(f"invalid empty label derived from {text!r}")
    return label


def format_summary_key(columns: list[str], values: tuple[str, ...]) -> str:
    return ";".join(f"{column}={value}" for column, value in zip(columns, values))


def format_key_list(keys: list[tuple[str, ...]]) -> str:
    if not keys:
        return "none"
    return ",".join("(" + ",".join(key) + ")" for key in keys[:5])


def run_output_dir(root: Path, variant: str) -> Path:
    if variant in {"", "."}:
        return root
    return root / variant


def metric_text(values: dict[str, str], metric: str) -> str:
    derived = derived_metric_value(values, metric)
    if derived is not None:
        return format_number(derived)
    value = values.get(metric, "")
    return value if value is not None else ""


def derived_metric_value(values: dict[str, str], metric: str) -> float | None:
    if metric == "full_interval_or_truth_contained_coverage_gap":
        return metric_gap(
            values,
            coverage_metric="mean_transcript_coverage",
            full_metric="full_interval_or_truth_contained_recall",
        )
    if metric == "full_interval_or_truth_contained_conversion_rate":
        return metric_ratio(
            values,
            numerator_metric="full_interval_or_truth_contained_recall",
            denominator_metric="mean_transcript_coverage",
        )
    if metric == "full_transcript_coverage_gap":
        return metric_gap(
            values,
            coverage_metric="mean_transcript_coverage",
            full_metric="full_transcript_recall",
        )
    if metric == "full_transcript_conversion_rate":
        return metric_ratio(
            values,
            numerator_metric="full_transcript_recall",
            denominator_metric="mean_transcript_coverage",
        )
    if metric == "full_transcript_kmer_coverage_gap":
        return metric_gap(
            values,
            coverage_metric="mean_transcript_kmer_coverage",
            full_metric="full_transcript_kmer_recall",
        )
    if metric == "full_transcript_kmer_conversion_rate":
        return metric_ratio(
            values,
            numerator_metric="full_transcript_kmer_recall",
            denominator_metric="mean_transcript_kmer_coverage",
        )
    return None


def metric_gap(values: dict[str, str], coverage_metric: str, full_metric: str) -> float | None:
    coverage = metric_float(values, coverage_metric)
    full = metric_float(values, full_metric)
    if coverage is None or full is None:
        return None
    return coverage - full


def metric_ratio(values: dict[str, str], numerator_metric: str, denominator_metric: str) -> float | None:
    numerator = metric_float(values, numerator_metric)
    denominator = metric_float(values, denominator_metric)
    if numerator is None or denominator is None or denominator <= 0.0:
        return None
    return numerator / denominator


def metric_float(values: dict[str, str], metric: str) -> float | None:
    value = values.get(metric, "")
    if value == "" and not metric.startswith("eval_"):
        value = values.get(f"eval_{metric}", "")
    return parse_float(value if value is not None else "")


def metric_row(
    row_type: str,
    seed: str,
    source: str,
    metric: str,
    base_values: dict[str, str],
    new_values: dict[str, str],
    base_path: Path,
    new_path: Path,
) -> tuple[dict[str, str], tuple[float | None, float | None]]:
    base = metric_text(base_values, metric)
    new = metric_text(new_values, metric)
    base_float = parse_float(base)
    new_float = parse_float(new)
    if base == "" or new == "":
        status = "missing"
        values = (base_float, new_float)
        delta = ""
        ratio = ""
    elif base_float is not None and new_float is not None:
        difference = new_float - base_float
        status = "ok" if math.isfinite(difference) else "missing"
        values = (base_float, new_float)
        delta = format_number(difference)
        ratio = format_number(finite_ratio(new_float, base_float))
    else:
        status = "same" if base == new else "different"
        values = (base_float, new_float)
        delta = ""
        ratio = ""
    return (
        make_row(
            row_type,
            seed,
            source,
            metric,
            status,
            base=base,
            new=new,
            delta=delta,
            ratio=ratio,
            base_path=base_path,
            new_path=new_path,
        ),
        values,
    )


def eval_gate_failed(
    metric: str,
    values: tuple[float | None, float | None],
    args: argparse.Namespace,
) -> bool:
    base, new = values
    delta = new - base if base is not None and new is not None else math.nan
    if not math.isfinite(delta):
        return metric in args.require_eval_nonnegative or metric in args.require_eval_nonincreasing
    if metric in args.require_eval_nonnegative and delta < -args.tolerance:
        return True
    if metric in args.require_eval_nonincreasing and delta > args.tolerance:
        return True
    return False


def add_numeric_values(
    numeric_values: dict[tuple[str, str], dict[str, list[float]]],
    source: str,
    metric: str,
    values: tuple[float | None, float | None],
) -> None:
    base, new = values
    if base is None and new is None:
        return
    item = numeric_values.setdefault((source, metric), {"base": [], "new": []})
    if base is not None:
        item["base"].append(base)
    if new is not None:
        item["new"].append(new)


def add_group_numeric_values(
    numeric_values: GroupNumericValues,
    group_key: GroupKey,
    source: str,
    metric: str,
    values: tuple[float | None, float | None],
) -> None:
    base, new = values
    if base is None and new is None:
        return
    item = numeric_values.setdefault((group_key, source, metric), {"base": [], "new": []})
    if base is not None:
        item["base"].append(base)
    if new is not None:
        item["new"].append(new)


def aggregate_row(
    row_type: str,
    source: str,
    metric: str,
    values: dict[str, list[float]],
    expected: int,
    reducer,
) -> dict[str, str]:
    base_values = values["base"]
    new_values = values["new"]
    base = reducer(base_values)
    new = reducer(new_values)
    delta = new - base
    complete = len(base_values) == len(new_values) == expected and math.isfinite(delta)
    return make_row(
        row_type,
        "",
        source,
        metric,
        "ok" if complete else "partial",
        base=format_number(base),
        new=format_number(new),
        delta=format_number(delta),
        ratio=format_number(finite_ratio(new, base)),
        note=f"base_seen={len(base_values)};new_seen={len(new_values)};expected={expected}",
    )


def add_new_report_requirements(
    rows: list[dict[str, str]],
    new_report: dict[str, str],
    required_new_report: dict[str, str],
    seed: str,
    new_path: Path,
) -> bool:
    failed = False
    for key, expected in required_new_report.items():
        actual = new_report.get(key, "")
        status = "ok" if key in new_report and actual == expected else "failed"
        failed = failed or status != "ok"
        rows.append(
            make_row(
                "new_report_requirement",
                seed,
                "report",
                key,
                status,
                new=actual,
                new_path=new_path,
                note=f"expected={expected}",
            )
        )
    return failed


def report_sum_passes(new_sum: float, minimum: float, tolerance: float) -> bool:
    return math.isfinite(new_sum) and new_sum + tolerance >= minimum


def add_new_report_sum_requirements(
    rows: list[dict[str, str]],
    numeric_values: dict[tuple[str, str], dict[str, list[float]]],
    required_new_report_sum: dict[str, float],
    expected: int,
    tolerance: float,
) -> bool:
    failed = False
    for metric, minimum in required_new_report_sum.items():
        values = numeric_values.get(("report", metric), {"base": [], "new": []})
        base_values = values["base"]
        new_values = values["new"]
        base_sum = sum_values(base_values)
        new_sum = sum_values(new_values)
        if not new_values:
            status = "missing"
        elif report_sum_passes(new_sum, minimum, tolerance):
            status = "ok"
        else:
            status = "failed"
        failed = failed or status != "ok"
        rows.append(
            make_row(
                "new_report_sum_requirement",
                "",
                "report",
                metric,
                status,
                base=format_number(base_sum),
                new=format_number(new_sum),
                delta=format_number(new_sum - base_sum),
                ratio=format_number(finite_ratio(new_sum, base_sum)),
                note=(
                    f"min_new_sum={format_threshold(minimum)};"
                    f"base_seen={len(base_values)};new_seen={len(new_values)};"
                    f"expected={expected}"
                ),
            )
        )
    return failed


def add_aggregate_eval_sum_delta_requirements(
    rows: list[dict[str, str]],
    numeric_values: dict[tuple[str, str], dict[str, list[float]]],
    requirements: list[DeltaRequirement],
    expected: int,
    tolerance: float,
) -> bool:
    return add_aggregate_sum_delta_requirements(
        rows,
        numeric_values,
        "eval",
        "aggregate_eval_sum_delta_requirement",
        requirements,
        expected,
        tolerance,
    )


def add_aggregate_sum_delta_requirements(
    rows: list[dict[str, str]],
    numeric_values: dict[tuple[str, str], dict[str, list[float]]],
    source: str,
    row_type: str,
    requirements: list[DeltaRequirement],
    expected: int,
    tolerance: float,
) -> bool:
    failed = False
    for metric, operator, threshold in requirements:
        values = numeric_values.get((source, metric), {"base": [], "new": []})
        base_values = values["base"]
        new_values = values["new"]
        base_sum = sum_values(base_values)
        new_sum = sum_values(new_values)
        delta = new_sum - base_sum
        if not base_values or not new_values:
            status = "missing"
        elif len(base_values) != expected or len(new_values) != expected:
            status = "partial"
        elif delta_requirement_passes(delta, operator, threshold, tolerance):
            status = "ok"
        else:
            status = "failed"
        failed = failed or status != "ok"
        rows.append(
            make_row(
                row_type,
                "",
                source,
                metric,
                status,
                base=format_number(base_sum),
                new=format_number(new_sum),
                delta=format_number(delta),
                ratio=format_number(finite_ratio(new_sum, base_sum)),
                note=(
                    f"require_delta{operator}{format_threshold(threshold)};"
                    f"base_seen={len(base_values)};new_seen={len(new_values)};"
                    f"expected={expected}"
                ),
            )
        )
    return failed


def add_summary_filter_group_candidate_delta_gate_requirements(
    rows: list[dict[str, str]],
    numeric_values: GroupNumericValues,
    group_expected: dict[GroupKey, int],
    groups: list[SummaryFilterGroup],
    tolerance: float,
) -> bool:
    failed = False
    for group in groups:
        if not group.candidate_delta_gates:
            continue
        group_label = format_summary_filter_group(group.filters)
        group_key = group.key
        expected = group_expected.get(group_key, 0)
        requirements = parse_delta_requirements(
            group.candidate_delta_gates,
            "--require-summary-filter-group-candidate-delta-gates",
        )
        for metric, operator, threshold in requirements:
            values = numeric_values.get(
                (group_key, "summary", metric),
                {"base": [], "new": []},
            )
            base_values = values["base"]
            new_values = values["new"]
            base_sum = sum_values(base_values)
            new_sum = sum_values(new_values)
            delta = new_sum - base_sum
            if not base_values or not new_values:
                status = "missing"
            elif len(base_values) != expected or len(new_values) != expected:
                status = "partial"
            elif delta_requirement_passes(delta, operator, threshold, tolerance):
                status = "ok"
            else:
                status = "failed"
            failed = failed or status != "ok"
            rows.append(
                make_row(
                    "aggregate_summary_sum_delta_requirement",
                    group_label,
                    "summary",
                    metric,
                    status,
                    base=format_number(base_sum),
                    new=format_number(new_sum),
                    delta=format_number(delta),
                    ratio=format_number(finite_ratio(new_sum, base_sum)),
                    base_path=",".join(str(path) for path in group.source_paths),
                    note=(
                        "summary_filter_group_candidate_delta_gate;"
                        f"require_delta{operator}{format_threshold(threshold)};"
                        f"base_seen={len(base_values)};new_seen={len(new_values)};"
                        f"expected={expected}"
                    ),
                )
            )
    return failed


def add_summary_filter_group_required_summary_delta_requirements(
    rows: list[dict[str, str]],
    numeric_values: GroupNumericValues,
    group_expected: dict[GroupKey, int],
    groups: list[SummaryFilterGroup],
    tolerance: float,
) -> bool:
    failed = False
    for group in groups:
        if not group.required_summary_sum_deltas:
            continue
        group_label = format_summary_filter_group(group.filters)
        group_key = group.key
        expected = group_expected.get(group_key, 0)
        requirements = parse_delta_requirements(
            group.required_summary_sum_deltas,
            "--summary-filter-groups required_summary_sum_delta",
        )
        for metric, operator, threshold in requirements:
            values = numeric_values.get(
                (group_key, "summary", metric),
                {"base": [], "new": []},
            )
            base_values = values["base"]
            new_values = values["new"]
            base_sum = sum_values(base_values)
            new_sum = sum_values(new_values)
            delta = new_sum - base_sum
            if not base_values or not new_values:
                status = "missing"
            elif len(base_values) != expected or len(new_values) != expected:
                status = "partial"
            elif delta_requirement_passes(delta, operator, threshold, tolerance):
                status = "ok"
            else:
                status = "failed"
            failed = failed or status != "ok"
            rows.append(
                make_row(
                    "aggregate_summary_sum_delta_requirement",
                    group_label,
                    "summary",
                    metric,
                    status,
                    base=format_number(base_sum),
                    new=format_number(new_sum),
                    delta=format_number(delta),
                    ratio=format_number(finite_ratio(new_sum, base_sum)),
                    base_path=",".join(str(path) for path in group.source_paths),
                    note=(
                        "summary_filter_group_required_summary_sum_delta;"
                        f"require_delta{operator}{format_threshold(threshold)};"
                        f"base_seen={len(base_values)};new_seen={len(new_values)};"
                        f"expected={expected}"
                    ),
                )
            )
    return failed


def add_summary_filter_group_eval_delta_requirements(
    rows: list[dict[str, str]],
    numeric_values: GroupNumericValues,
    group_expected: dict[GroupKey, int],
    groups: list[SummaryFilterGroup],
    tolerance: float,
) -> bool:
    failed = False
    for group in groups:
        if not group.required_eval_sum_deltas:
            continue
        group_label = format_summary_filter_group(group.filters)
        group_key = group.key
        expected = group_expected.get(group_key, 0)
        requirements = parse_delta_requirements(
            group.required_eval_sum_deltas,
            "--summary-filter-groups required_eval_sum_delta",
        )
        for metric, operator, threshold in requirements:
            values = numeric_values.get(
                (group_key, "eval", metric),
                {"base": [], "new": []},
            )
            base_values = values["base"]
            new_values = values["new"]
            base_sum = sum_values(base_values)
            new_sum = sum_values(new_values)
            delta = new_sum - base_sum
            if not base_values or not new_values:
                status = "missing"
            elif len(base_values) != expected or len(new_values) != expected:
                status = "partial"
            elif delta_requirement_passes(delta, operator, threshold, tolerance):
                status = "ok"
            else:
                status = "failed"
            failed = failed or status != "ok"
            rows.append(
                make_row(
                    "summary_filter_group_eval_sum_delta_requirement",
                    group_label,
                    "eval",
                    metric,
                    status,
                    base=format_number(base_sum),
                    new=format_number(new_sum),
                    delta=format_number(delta),
                    ratio=format_number(finite_ratio(new_sum, base_sum)),
                    base_path=",".join(str(path) for path in group.source_paths),
                    note=(
                        f"require_delta{operator}{format_threshold(threshold)};"
                        f"base_seen={len(base_values)};new_seen={len(new_values)};"
                        f"expected={expected}"
                    ),
                )
            )
    return failed


def add_summary_filter_group_report_sum_requirements(
    rows: list[dict[str, str]],
    numeric_values: GroupNumericValues,
    group_expected: dict[GroupKey, int],
    groups: list[SummaryFilterGroup],
    tolerance: float,
) -> bool:
    failed = False
    for group in groups:
        if not group.required_report_sums:
            continue
        group_label = format_summary_filter_group(group.filters)
        group_key = group.key
        expected = group_expected.get(group_key, 0)
        requirements = parse_minimum_sum_requirements(
            group.required_report_sums,
            "--summary-filter-groups required_report_sum",
        )
        for metric, minimum in requirements.items():
            values = numeric_values.get(
                (group_key, "report", metric),
                {"base": [], "new": []},
            )
            base_values = values["base"]
            new_values = values["new"]
            base_sum = sum_values(base_values)
            new_sum = sum_values(new_values)
            if not new_values:
                status = "missing"
            elif len(new_values) != expected:
                status = "partial"
            elif report_sum_passes(new_sum, minimum, tolerance):
                status = "ok"
            else:
                status = "failed"
            failed = failed or status != "ok"
            rows.append(
                make_row(
                    "summary_filter_group_report_sum_requirement",
                    group_label,
                    "report",
                    metric,
                    status,
                    base=format_number(base_sum),
                    new=format_number(new_sum),
                    delta=format_number(new_sum - base_sum),
                    ratio=format_number(finite_ratio(new_sum, base_sum)),
                    base_path=",".join(str(path) for path in group.source_paths),
                    note=(
                        f"min_new_sum={format_threshold(minimum)};"
                        f"base_seen={len(base_values)};new_seen={len(new_values)};"
                        f"expected={expected}"
                    ),
                )
            )
    return failed


def delta_requirement_passes(
    delta: float,
    operator: str,
    threshold: float,
    tolerance: float,
) -> bool:
    # The delta is nonfinite if either sum or the subtraction overflows.
    if not math.isfinite(delta):
        return False
    if operator == "<=":
        return delta <= threshold + tolerance
    if operator == ">=":
        return delta + tolerance >= threshold
    raise ValueError(f"unknown delta operator: {operator}")


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else math.nan


def sum_values(values: list[float]) -> float:
    return sum(values)


def parse_float(value: str) -> float | None:
    if value == "":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if not math.isfinite(parsed):
        return None
    return parsed


def format_number(value: float) -> str:
    value = float(value)
    if not math.isfinite(value):
        return ""
    if value.is_integer():
        return str(int(value))
    return f"{value:.12g}"


def make_row(
    row_type: str,
    seed: str,
    source: str,
    metric: str,
    status: str,
    *,
    base: str = "",
    new: str = "",
    delta: str = "",
    ratio: str = "",
    base_path: Path | str = "",
    new_path: Path | str = "",
    note: str = "",
) -> dict[str, str]:
    return {
        "row_type": row_type,
        "seed": seed,
        "source": source,
        "metric": metric,
        "status": status,
        "base": base,
        "new": new,
        "delta": delta,
        "ratio": ratio,
        "base_path": str(base_path),
        "new_path": str(new_path),
        "note": note,
    }


def write_tsv(
    path: Path | None, rows: list[dict[str, str]], *, preflight: ReportDestination | None = None
) -> None:
    if path is None:
        write_lf_tsv(sys.stdout, FIELDNAMES, rows)
        return
    write_report_tsv(path, FIELDNAMES, rows, preflight=preflight)
    print_output_path(path)


if __name__ == "__main__":
    raise SystemExit(main())
