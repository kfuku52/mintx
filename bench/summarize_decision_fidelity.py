#!/usr/bin/env python3
"""Aggregate decision-fidelity benchmark runs and paired uncertainty."""

from __future__ import annotations

import argparse
import csv
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path


HIGHER_IS_BETTER = [
    "gene_de_mcc",
    "isoform_switch_auprc",
    "log2_fold_change_concordance",
]
LOWER_IS_BETTER = [
    "gene_de_false_positive_rate",
    "effect_direction_reversal_rate",
    "end_to_end_seconds",
    "end_to_end_peak_rss_bytes",
]
PRIMARY_METRICS = HIGHER_IS_BETTER + LOWER_IS_BETTER
DRIVER_METRICS = [
    "assembly_eval_full_transcript_recall",
    "assembly_eval_partial_or_full_recall",
    "assembly_eval_kmer_precision",
    "assembly_eval_kmer_recall",
    "assembly_eval_path_chimeric_rate",
    "salmon_percent_mapped_mean",
    "truth_assigned_quantified_read_fraction",
    "assigned_truth_transcripts",
    "mean_assigned_records_per_truth_transcript",
]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", action="append", required=True, type=Path)
    parser.add_argument(
        "--replace-runs",
        action="append",
        default=[],
        type=Path,
        help=(
            "replacement result tables; unique case_id/tool rows within each "
            "table replace matching --runs rows and may add new profiles. "
            "Later replacement tables override earlier ones"
        ),
    )
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--bootstrap-replicates", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=20260716)
    parser.add_argument("--expected-cases", type=int, default=25)
    args = parser.parse_args(argv)
    args.outdir.mkdir(parents=True, exist_ok=True)

    replacement_tables = [read_tsv(path) for path in args.replace_runs]
    for path, table in zip(args.replace_runs, replacement_tables):
        identities = [(row.get("case_id", ""), row.get("tool", "")) for row in table]
        if len(identities) != len(set(identities)):
            raise SystemExit(f"duplicate case_id/tool rows within --replace-runs {path}")
    rows = merge_run_rows(
        [row for path in args.runs for row in read_tsv(path)],
        [row for table in replacement_tables for row in table],
    )
    identities = [(row.get("case_id", ""), row.get("tool", "")) for row in rows]
    if len(identities) != len(set(identities)):
        raise SystemExit("duplicate case_id/tool rows across --runs inputs")
    ok_rows = [row for row in rows if row.get("status") == "ok"]
    if not ok_rows:
        raise SystemExit("no successful benchmark rows")
    nonoracle = [row for row in ok_rows if row["tool"] != "oracle"]
    pareto_rows = mark_pareto(nonoracle)
    pareto_cases = pareto_case_keys(pareto_rows)
    noninferior_cases = mark_scientific_noninferiority(nonoracle)
    tool_summary = summarize_tools(
        rows,
        ok_rows,
        pareto_cases,
        noninferior_cases,
        args.expected_cases,
    )
    scenario_summary = summarize_scenarios(ok_rows)
    paired = paired_vs_mintx(
        ok_rows,
        args.bootstrap_replicates,
        args.seed,
    )
    validation = validation_checks(rows, ok_rows, args.expected_cases)

    write_tsv(args.outdir / "all_runs.tsv", rows)
    write_tsv(args.outdir / "tool_summary.tsv", tool_summary)
    write_tsv(args.outdir / "scenario_summary.tsv", scenario_summary)
    write_tsv(
        args.outdir / "paired_vs_mintx.tsv",
        paired,
        fieldnames=[
            "comparison_tool",
            "baseline_tool",
            "metric",
            "direction",
            "paired_cases",
            "paired_seeds",
            "bootstrap_unit",
            "comparison_mean",
            "baseline_mean",
            "mean_delta_comparison_minus_mintx",
            "bootstrap_ci95_lower",
            "bootstrap_ci95_upper",
            "comparison_better_cases",
            "ties",
        ],
    )
    write_tsv(
        args.outdir / "pareto_by_case.tsv",
        pareto_rows,
        fieldnames=[
            "case_id",
            "seed",
            "scenario",
            "tool",
            "pareto",
            "dominated_by",
            *PRIMARY_METRICS,
        ],
    )
    write_tsv(args.outdir / "validation_checks.tsv", validation)
    print(args.outdir / "tool_summary.tsv")
    return 0


def summarize_tools(
    all_rows: list[dict[str, str]],
    ok_rows: list[dict[str, str]],
    pareto_cases: set[tuple[str, str]],
    noninferior_cases: set[tuple[str, str]],
    expected_cases: int,
) -> list[dict[str, object]]:
    all_by_tool = group(all_rows, "tool")
    ok_by_tool = group(ok_rows, "tool")
    result: list[dict[str, object]] = []
    for tool in sorted(all_by_tool, key=tool_sort_key):
        tool_all = all_by_tool[tool]
        tool_ok = ok_by_tool.get(tool, [])
        row: dict[str, object] = {
            "tool": tool,
            "expected_cases": expected_cases,
            "attempted_cases": len(tool_all),
            "completed_cases": len(tool_ok),
            "completion_rate": format_float(len(tool_ok) / expected_cases),
            "failed_cases": sum(item.get("status") != "ok" for item in tool_all),
            "scenarios_completed": len({item["scenario"] for item in tool_ok}),
            "seeds_completed": len({item["seed"] for item in tool_ok}),
        }
        for metric in (
            PRIMARY_METRICS
            + DRIVER_METRICS
            + [
                "gene_de_precision",
                "gene_de_recall",
                "isoform_switch_mcc",
            ]
        ):
            values = numeric_values(tool_ok, metric)
            row[f"{metric}_mean"] = (
                format_float(statistics.fmean(values)) if values else ""
            )
            row[f"{metric}_median"] = (
                format_float(statistics.median(values)) if values else ""
            )
            row[f"{metric}_min"] = format_float(min(values)) if values else ""
            row[f"{metric}_max"] = format_float(max(values)) if values else ""
        if tool == "oracle":
            row["pareto_cases"] = ""
            row["pareto_share"] = ""
            row["scientifically_noninferior_cases"] = ""
            row["scientifically_noninferior_share"] = ""
        else:
            pareto_count = sum(
                (item["case_id"], tool) in pareto_cases for item in tool_ok
            )
            noninferior_count = sum(
                (item["case_id"], tool) in noninferior_cases for item in tool_ok
            )
            row["pareto_cases"] = pareto_count
            row["pareto_share"] = (
                format_float(pareto_count / len(tool_ok)) if tool_ok else ""
            )
            row["scientifically_noninferior_cases"] = noninferior_count
            row["scientifically_noninferior_share"] = (
                format_float(noninferior_count / len(tool_ok)) if tool_ok else ""
            )
        result.append(row)
    return result


def summarize_scenarios(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[(row["tool"], row["scenario"])].append(row)
    result: list[dict[str, object]] = []
    for (tool, scenario), group_rows in sorted(
        grouped.items(), key=lambda item: (tool_sort_key(item[0][0]), item[0][1])
    ):
        output: dict[str, object] = {
            "tool": tool,
            "scenario": scenario,
            "cases": len(group_rows),
        }
        for metric in PRIMARY_METRICS + DRIVER_METRICS:
            values = numeric_values(group_rows, metric)
            output[f"{metric}_mean"] = (
                format_float(statistics.fmean(values)) if values else ""
            )
            output[f"{metric}_median"] = (
                format_float(statistics.median(values)) if values else ""
            )
        result.append(output)
    return result


def paired_vs_mintx(
    rows: list[dict[str, str]],
    bootstrap_replicates: int,
    seed: int,
) -> list[dict[str, object]]:
    by_tool_case = {(row["tool"], row["case_id"]): row for row in rows}
    tools = sorted(
        {row["tool"] for row in rows if row["tool"] != "mintx"}, key=tool_sort_key
    )
    result: list[dict[str, object]] = []
    rng = random.Random(seed)
    for tool in tools:
        cases = sorted(
            case
            for candidate, case in by_tool_case
            if candidate == tool and ("mintx", case) in by_tool_case
        )
        for metric in PRIMARY_METRICS:
            paired_records = [
                (
                    case,
                    safe_float(by_tool_case[(tool, case)].get(metric)),
                    safe_float(by_tool_case[("mintx", case)].get(metric)),
                )
                for case in cases
            ]
            paired_records = [
                record
                for record in paired_records
                if all(math.isfinite(value) for value in record[1:])
            ]
            pairs = [(candidate, mintx) for _, candidate, mintx in paired_records]
            if not pairs:
                continue
            deltas = [candidate - mintx for candidate, mintx in pairs]
            seed_deltas: dict[str, list[float]] = defaultdict(list)
            for (case, _, _), delta in zip(paired_records, deltas):
                seed_deltas[by_tool_case[(tool, case)]["seed"]].append(delta)
            cluster_means = [
                statistics.fmean(values) for values in seed_deltas.values()
            ]
            lower, upper = bootstrap_mean_ci(cluster_means, bootstrap_replicates, rng)
            result.append(
                {
                    "comparison_tool": tool,
                    "baseline_tool": "mintx",
                    "metric": metric,
                    "direction": "higher_is_better"
                    if metric in HIGHER_IS_BETTER
                    else "lower_is_better",
                    "paired_cases": len(deltas),
                    "paired_seeds": len(seed_deltas),
                    "bootstrap_unit": "seed",
                    "comparison_mean": format_float(
                        statistics.fmean(pair[0] for pair in pairs)
                    ),
                    "baseline_mean": format_float(
                        statistics.fmean(pair[1] for pair in pairs)
                    ),
                    "mean_delta_comparison_minus_mintx": format_float(
                        statistics.fmean(deltas)
                    ),
                    "bootstrap_ci95_lower": format_float(lower),
                    "bootstrap_ci95_upper": format_float(upper),
                    "comparison_better_cases": sum(
                        (delta > 0 if metric in HIGHER_IS_BETTER else delta < 0)
                        for delta in deltas
                    ),
                    "ties": sum(delta == 0 for delta in deltas),
                }
            )
    return result


def bootstrap_mean_ci(
    values: list[float],
    replicates: int,
    rng: random.Random,
) -> tuple[float, float]:
    if len(values) == 1 or replicates <= 1:
        return values[0], values[0]
    samples = []
    for _ in range(replicates):
        samples.append(statistics.fmean(rng.choice(values) for _ in values))
    samples.sort()
    return percentile(samples, 0.025), percentile(samples, 0.975)


def percentile(values: list[float], quantile: float) -> float:
    position = (len(values) - 1) * quantile
    low = math.floor(position)
    high = math.ceil(position)
    if low == high:
        return values[low]
    fraction = position - low
    return values[low] * (1 - fraction) + values[high] * fraction


def mark_pareto(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    by_case = group(rows, "case_id")
    result: list[dict[str, object]] = []
    for case, case_rows in sorted(by_case.items()):
        for candidate in case_rows:
            dominated_by = []
            for other in case_rows:
                if other["tool"] == candidate["tool"]:
                    continue
                if dominates(other, candidate):
                    dominated_by.append(other["tool"])
            result.append(
                {
                    "case_id": case,
                    "seed": candidate["seed"],
                    "scenario": candidate["scenario"],
                    "tool": candidate["tool"],
                    "pareto": int(not dominated_by),
                    "dominated_by": ",".join(sorted(dominated_by)),
                    **{metric: candidate.get(metric, "") for metric in PRIMARY_METRICS},
                }
            )
    return result


def pareto_case_keys(rows: list[dict[str, object]]) -> set[tuple[str, str]]:
    return {
        (str(row["case_id"]), str(row["tool"]))
        for row in rows
        if safe_float(row.get("pareto")) == 1
    }


def dominates(left: dict[str, str], right: dict[str, str]) -> bool:
    left_values = {metric: safe_float(left.get(metric)) for metric in PRIMARY_METRICS}
    right_values = {metric: safe_float(right.get(metric)) for metric in PRIMARY_METRICS}
    if not all(math.isfinite(value) for value in left_values.values()):
        return False
    if not all(math.isfinite(value) for value in right_values.values()):
        return False
    no_worse = all(left_values[m] >= right_values[m] for m in HIGHER_IS_BETTER) and all(
        left_values[m] <= right_values[m] for m in LOWER_IS_BETTER
    )
    strictly_better = any(
        left_values[m] > right_values[m] for m in HIGHER_IS_BETTER
    ) or any(left_values[m] < right_values[m] for m in LOWER_IS_BETTER)
    return no_worse and strictly_better


def mark_scientific_noninferiority(rows: list[dict[str, str]]) -> set[tuple[str, str]]:
    by_case = group(rows, "case_id")
    result: set[tuple[str, str]] = set()
    for case, case_rows in by_case.items():
        best_mcc = max(safe_float(row.get("gene_de_mcc")) for row in case_rows)
        best_auprc = max(
            safe_float(row.get("isoform_switch_auprc")) for row in case_rows
        )
        best_fpr = min(
            safe_float(row.get("gene_de_false_positive_rate")) for row in case_rows
        )
        for row in case_rows:
            if (
                safe_float(row.get("gene_de_mcc")) >= best_mcc - 0.02
                and safe_float(row.get("isoform_switch_auprc")) >= best_auprc - 0.05
                and safe_float(row.get("gene_de_false_positive_rate"))
                <= best_fpr + 0.02
            ):
                result.add((case, row["tool"]))
    return result


def validation_checks(
    all_rows: list[dict[str, str]],
    ok_rows: list[dict[str, str]],
    expected_cases: int,
) -> list[dict[str, object]]:
    result: list[dict[str, object]] = []
    tools = sorted({row["tool"] for row in all_rows}, key=tool_sort_key)
    for tool in tools:
        completed = sum(row["tool"] == tool for row in ok_rows)
        result.append(
            {
                "check": f"completion:{tool}",
                "status": "pass" if completed == expected_cases else "fail",
                "observed": completed,
                "expected": expected_cases,
                "note": "successful cases",
            }
        )
    oracle = [
        row
        for row in ok_rows
        if row["tool"] == "oracle" and row.get("scenario") == "clean"
    ]
    oracle_checks = [
        ("oracle_gene_de_mcc", "gene_de_mcc", 0.95, "minimum"),
        ("oracle_isoform_switch_auprc", "isoform_switch_auprc", 0.90, "minimum"),
        ("oracle_gene_de_fpr", "gene_de_false_positive_rate", 0.05, "maximum"),
    ]
    for name, metric, threshold, mode in oracle_checks:
        values = numeric_values(oracle, metric)
        if not values:
            passed = False
            observed = math.nan
        elif mode == "minimum":
            observed = min(values)
            passed = observed >= threshold
        else:
            observed = max(values)
            passed = observed <= threshold
        result.append(
            {
                "check": name,
                "status": "pass" if passed else "fail",
                "observed": format_float(observed),
                "expected": f"{mode} {threshold}",
                "note": "oracle pipeline gate across completed clean cases",
            }
        )
    result.extend(mintx_acceptance_checks(ok_rows))
    return result


def mintx_acceptance_checks(ok_rows: list[dict[str, str]]) -> list[dict[str, object]]:
    nonoracle = [row for row in ok_rows if row["tool"] != "oracle"]
    by_tool = group(nonoracle, "tool")
    if "mintx" not in by_tool:
        return [
            {
                "check": "mintx_overall_acceptance",
                "status": "fail",
                "observed": "missing",
                "expected": "all scientific and resource gates pass",
                "note": "MinTx rows are required",
            }
        ]

    means: dict[str, dict[str, float]] = {}
    for tool, rows in by_tool.items():
        means[tool] = {
            metric: statistics.fmean(numeric_values(rows, metric))
            for metric in PRIMARY_METRICS
        }
    mintx = means["mintx"]
    best_mcc = max(values["gene_de_mcc"] for values in means.values())
    best_switch = max(values["isoform_switch_auprc"] for values in means.values())
    best_fpr = min(values["gene_de_false_positive_rate"] for values in means.values())
    scientific = [
        (
            "mintx_gene_de_noninferiority",
            mintx["gene_de_mcc"],
            best_mcc - 0.02,
            mintx["gene_de_mcc"] >= best_mcc - 0.02,
            "mean MCC must be within 0.02 of the best non-oracle mean",
        ),
        (
            "mintx_isoform_switch_noninferiority",
            mintx["isoform_switch_auprc"],
            best_switch - 0.05,
            mintx["isoform_switch_auprc"] >= best_switch - 0.05,
            "mean AUPRC must be within 0.05 of the best non-oracle mean",
        ),
        (
            "mintx_gene_de_fpr_guardrail",
            mintx["gene_de_false_positive_rate"],
            best_fpr + 0.02,
            mintx["gene_de_false_positive_rate"] <= best_fpr + 0.02,
            "mean FPR must be within +0.02 of the lowest non-oracle mean",
        ),
    ]
    result: list[dict[str, object]] = [
        {
            "check": name,
            "status": "pass" if passed else "fail",
            "observed": format_float(observed),
            "expected": f"threshold {format_float(threshold)}",
            "note": note,
        }
        for name, observed, threshold, passed, note in scientific
    ]

    quality_frontier = [
        tool
        for tool, values in means.items()
        if tool != "mintx"
        and values["gene_de_mcc"] >= best_mcc - 0.02
        and values["isoform_switch_auprc"] >= best_switch - 0.05
        and values["gene_de_false_positive_rate"] <= best_fpr + 0.02
    ]
    if quality_frontier:
        comparator = min(
            quality_frontier, key=lambda tool: means[tool]["end_to_end_seconds"]
        )
        speedup = means[comparator]["end_to_end_seconds"] / mintx["end_to_end_seconds"]
        resource_pass = speedup >= 2.0
        note = f"versus fastest quality-frontier comparator {comparator}"
    else:
        comparator = "none"
        speedup = math.nan
        resource_pass = False
        note = "no non-MinTx tool met the joint mean-quality frontier"
    result.append(
        {
            "check": "mintx_end_to_end_speedup",
            "status": "pass" if resource_pass else "fail",
            "observed": format_float(speedup),
            "expected": "minimum 2.0x",
            "note": note,
        }
    )
    overall = all(passed for _, _, _, passed, _ in scientific) and resource_pass
    result.append(
        {
            "check": "mintx_overall_acceptance",
            "status": "pass" if overall else "fail",
            "observed": "all gates passed" if overall else "one or more gates failed",
            "expected": "all scientific and resource gates pass",
            "note": f"resource comparator: {comparator}",
        }
    )
    return result


def group(rows: list[dict[str, str]], key: str) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row[key]].append(row)
    return grouped


def merge_run_rows(
    base_rows: list[dict[str, str]], replacement_rows: list[dict[str, str]]
) -> list[dict[str, str]]:
    def identity(row: dict[str, str]) -> tuple[str, str]:
        return row.get("case_id", ""), row.get("tool", "")

    base_keys = [identity(row) for row in base_rows]
    if len(base_keys) != len(set(base_keys)):
        raise SystemExit("duplicate case_id/tool rows across --runs inputs")
    replacement_keys = [identity(row) for row in replacement_rows]

    rows_by_key = dict(zip(base_keys, base_rows))
    ordered_keys = list(base_keys)
    for key, row in zip(replacement_keys, replacement_rows):
        if key not in rows_by_key:
            ordered_keys.append(key)
        rows_by_key[key] = row
    return [rows_by_key[key] for key in ordered_keys]


def numeric_values(rows: list[dict[str, str]], metric: str) -> list[float]:
    values = [safe_float(row.get(metric)) for row in rows]
    return [value for value in values if math.isfinite(value)]


def safe_float(value: object) -> float:
    try:
        return float(str(value))
    except (TypeError, ValueError):
        return math.nan


def format_float(value: float) -> str:
    return f"{value:.12g}" if math.isfinite(value) else ""


def tool_sort_key(tool: str) -> tuple[int, str]:
    order = {
        "oracle": 0,
        "mintx": 1,
        "mintx_unitigs": 2,
        "mintx_precise": 3,
        "rnaspades": 4,
        "trinity": 5,
        "rnabloom": 6,
        "translig": 7,
    }
    return order.get(tool, 99), tool


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(
    path: Path,
    rows: list[dict[str, object]],
    fieldnames: list[str] | None = None,
) -> None:
    if not rows and not fieldnames:
        raise ValueError(f"cannot write empty TSV without fieldnames: {path}")
    fieldnames = list(fieldnames or [])
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
